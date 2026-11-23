"""This script computes steps 8a to 11 of the hand-worked example deck (build_hand_example.js) for the workflow with
options B and C.

It uses the example of hand_example_numbers.py: two parameters a (ln k0(Ar) of H + O2 + M at 1000 K) and b (ln k of
H + O2 <=> O + OH at 1000 K), three measurements A, B and C, the other parameters at their published values, and the
linear model of step 7 in each mechanism (ln tau = published ln tau + S_a a + S_b b).
- Step 8a (B): one linear program for each mechanism finds its smallest total increase r_i of the uncertainties,
  as start_point.py does. Each point with r_i > 0 then gets the margin of one measurement uncertainty: u_i (2 + r_i).
  The start point of each mechanism is its solution of the linear program. For comparison only, the script also
  computes one shared increase for all mechanisms. The region of step 8b is the wider of the B range and the linear C interval (99.9 %), made 1.5
  times wider and cut to the allowed box, as in start_point.region.
- Step 8b: quadratic surrogates of ln tau in (a, b), fitted to direct simulations of Burke H2 at 40 Sobol samples, one
  time over the allowed box and one time over the region; every 5th sample is held back.
- Steps 9B and 10B: the lowest and highest a and b with |miss_i| <= the increased uncertainty (9B), and with each
  increased uncertainty made wider by 0.1 u_i (10B). The ends of 9B are simulated directly.
- Step 9C: the posterior on a grid of (a, b), with each lambda of a source integrated over its log-uniform prior
  from 1 to 30 (each of A, B and C is its own source here); the 95 % interval of a and b, and the median of each
  lambda.
- Step 11: the overlap of the B ranges, and the C intervals side by side; and the ranges with one shared increase.
This script writes deck/hand_example/workflow.json and the figures fig_w_*.png.
usage: python hand_example_workflow.py   (from k_ranges/deck; run hand_example_numbers.py first)
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.stats import qmc

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
import core                                          # noqa: E402
import hand_example_numbers as base                  # noqa: E402
import parameter_space as space                      # noqa: E402
import simulate                                      # noqa: E402

OUT = base.OUT
LABELS = list(base.MEASUREMENTS)
ROWS = list(base.MEASUREMENTS.values())
NAMES = list(core.MECHANISMS)
MECHANISM_COLOURS = {"Burke H2": "#0000D0", "Glarborg 2018": "#D00000", "GRI-Mech 3.0": "#008000"}
MARGIN = 1.0
PROVEN_WIDEN = 0.1
REGION_FACTOR = 1.5
C_QUANTILE_SIGMAS = 3.29
LAMBDA = np.geomspace(1.0, 30.0, 200)                # equal steps in ln lambda: the log-uniform prior
GRID = 251
SAMPLES = 40


def shared_increase(models, u):
    """Return the step of each mechanism and r (one per measurement) with the smallest sum of r such that
    |miss + S step| <= u (1 + r) in every mechanism, inside each allowed box."""
    count, n = len(ROWS), 2 * len(NAMES)
    rows_ub, rhs = [], []
    for m, name in enumerate(NAMES):
        miss, S, low, high = models[name]
        for k, i in enumerate(ROWS):
            for sign in (1, -1):
                row = np.zeros(n + count)
                row[2 * m:2 * m + 2] = sign * S[i]
                row[n + k] = -u[i]
                rows_ub.append(row)
                rhs.append(u[i] - sign * miss[i])
    bounds = [b for name in NAMES for b in zip(models[name][2], models[name][3])] + [(0, None)] * count
    result = linprog(np.r_[np.zeros(n), np.ones(count)], A_ub=np.array(rows_ub), b_ub=np.array(rhs), bounds=bounds,
                     method="highs")
    steps = {name: result.x[2 * m:2 * m + 2] for m, name in enumerate(NAMES)}
    return steps, result.x[n:]


def effective(u, half_widths):
    """Return a copy of u with the half-widths of the example rows replaced (base.ranges reads u[rows])."""
    full = u.copy()
    full[ROWS] = half_widths
    return full


def point_likelihood(m, u_i):
    """Return the likelihood of the misses m (any shape) of one measurement, with sigma = lambda u_i / 2 and lambda
    integrated over its log-uniform prior."""
    sigma = LAMBDA * u_i / 2
    m = np.asarray(m)[..., None]
    return np.mean(np.exp(-0.5 * (m / sigma) ** 2) / (np.sqrt(2 * np.pi) * sigma), axis=-1)


def posterior(miss, S, u, low, high):
    """Return the grid, the normalised posterior on it, the 95 % interval of a and of b, and the median lambda of each
    measurement."""
    a, b = np.meshgrid(np.linspace(low[0], high[0], GRID), np.linspace(low[1], high[1], GRID), indexing="ij")
    likelihoods = [point_likelihood(miss[i] + S[i, 0] * a + S[i, 1] * b, u[i]) for i in ROWS]
    weight = np.prod(likelihoods, axis=0)
    weight /= weight.sum()
    intervals = []
    for axis, values in ((1, a[:, 0]), (0, b[0, :])):
        marginal = weight.sum(axis=axis)
        cumulative = np.cumsum(marginal)
        intervals.append([float(np.interp(0.025, cumulative, values)), float(np.interp(0.975, cumulative, values))])
    lambdas = {}
    for label, i, like in zip(LABELS, ROWS, likelihoods):
        m = (miss[i] + S[i, 0] * a + S[i, 1] * b)[..., None]
        sigma = LAMBDA * u[i] / 2
        given = np.exp(-0.5 * (m / sigma) ** 2) / (np.sqrt(2 * np.pi) * sigma) / LAMBDA.size / like[..., None]
        density = np.einsum("ij,ijk->k", weight, given)
        cumulative = np.cumsum(density) / density.sum()
        lambdas[label] = float(np.interp(0.5, cumulative, LAMBDA))
    return a, b, weight, intervals, lambdas


def highest_density_level(weight, mass=0.95):
    """Return the posterior value whose contour holds the given mass."""
    values = np.sort(weight.ravel())[::-1]
    return values[np.searchsorted(np.cumsum(values), mass)]


def region(miss, S, u, u_with_margin, low, high, start):
    """Return the region of step 8b around a start point, as start_point.region computes it, with its B range and C
    interval (all as changes from the published values)."""
    b_ends = base.ranges(miss + S @ start, S, effective(u, u_with_margin), ROWS, low - start, high - start)
    b_range = np.array([[b_ends["a_low"][0], b_ends["a_high"][0]], [b_ends["b_low"][1], b_ends["b_high"][1]]]) + start[:, None]
    m = (miss + S @ start)[ROWS]
    sigma = u[ROWS] / 2
    factor = np.maximum(1.0, np.abs(m / sigma))               # one point per source: the RMS is |miss| / sigma
    weight = 1.0 / (factor * sigma) ** 2
    A = S[ROWS]
    covariance = np.linalg.inv(A.T @ (weight[:, None] * A) + np.diag(1.0 / (high - low) ** 2))
    centre = start - covariance @ (A.T @ (weight * m))
    half = C_QUANTILE_SIGMAS * np.sqrt(np.diag(covariance))
    c_range = np.column_stack([centre - half, centre + half])
    wide = np.column_stack([np.minimum(b_range[:, 0], c_range[:, 0]), np.maximum(b_range[:, 1], c_range[:, 1])])
    middle, half_width = wide.mean(axis=1), REGION_FACTOR * (wide[:, 1] - wide[:, 0]) / 2
    final = np.column_stack([np.maximum(low, middle - half_width), np.minimum(high, middle + half_width)])
    return b_range, c_range, final


def bands_figure(path, miss, S, half_widths, low, high, zoom=None, fill=None, dashed=None, markers=(), outline=None):
    """Draw the band |miss_i + S_i x| <= half-width of each measurement in the (a, b) plane."""
    fig, ax = plt.subplots(figsize=(9, 7.6))
    lo, hi = (low, high) if zoom is None else zoom
    a = np.linspace(lo[0], hi[0], 400)
    for label, i, w in zip(LABELS, ROWS, half_widths):
        for edge in (-1, 1):
            ax.plot(a, (edge * w - miss[i] - S[i, 0] * a) / S[i, 1], color=base.COLOURS[label], lw=3,
                    label=label if edge == -1 else None)
            if dashed is not None:
                ax.plot(a, (edge * dashed[LABELS.index(label)] - miss[i] - S[i, 0] * a) / S[i, 1],
                        color=base.COLOURS[label], lw=1.5, ls="--")
    in_box = lambda ga, gb: (ga >= low[0]) & (ga <= high[0]) & (gb >= low[1]) & (gb <= high[1])
    if fill is not None:
        ga, gb = np.meshgrid(np.linspace(lo[0], hi[0], 1201), np.linspace(lo[1], hi[1], 1201))
        inside = in_box(ga, gb)
        for i, w in zip(ROWS, fill):
            inside &= np.abs(miss[i] + S[i, 0] * ga + S[i, 1] * gb) <= w + 1e-12
        if inside.any():
            ax.contourf(ga, gb, inside.astype(float), levels=[0.5, 1.5], colors=["#000000"], alpha=0.35)
    if outline is not None:
        ga, gb = np.meshgrid(np.linspace(lo[0], hi[0], 1201), np.linspace(lo[1], hi[1], 1201))
        inside = in_box(ga, gb)
        for i, w in zip(ROWS, outline):
            inside &= np.abs(miss[i] + S[i, 0] * ga + S[i, 1] * gb) <= w
        ax.contour(ga, gb, inside.astype(float), levels=[0.5], colors=["#000000"], linewidths=2.5, linestyles="--")
    ax.plot([low[0], high[0], high[0], low[0], low[0]], [low[1], low[1], high[1], high[1], low[1]], color="#000000", lw=4)
    for x, style, text in markers:
        ax.plot(*x, style[0], color=style[1], ms=style[2], mew=4)
        if text:
            ax.annotate(text, x, xytext=(12, -30), textcoords="offset points", fontsize=18,
                        bbox=dict(facecolor="white", edgecolor="none", pad=1))
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    ax.set_xlabel("a = change of ln k0(Ar), H + O2 + M")
    ax.set_ylabel("b = change of ln k, H + O2 -> O + OH")
    ax.legend(loc="upper left", frameon=False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def surrogate_test(parameters, measurements, cases):
    """Fit quadratics in (a, b) to direct simulations of Burke H2 at the samples of each case (a dict: name -> the
    changes (a, b) of SAMPLES samples); every 5th sample is held back. Return the held-back error of each measurement
    (in u) and the spread of ln tau, and draw the parity figure of A."""
    name = "Burke H2"
    published = parameters.loc[[base.ROW_A, base.ROW_B], name].to_numpy()
    model = simulate.Mechanism(name, parameters)
    held = np.arange(SAMPLES) % 5 == 4
    u = measurements.uncertainty_2sigma.to_numpy()
    result = {}
    for case, x in cases.items():
        ln_tau = np.empty((SAMPLES, len(ROWS)))
        for s, step in enumerate(x):
            point = parameters.loc[parameters[name].notna(), name].copy()
            point[base.ROW_A], point[base.ROW_B] = published + step
            model.set_point(point)
            for k, i in enumerate(ROWS):
                ln_tau[s, k] = np.log(model.ignition_delay(measurements.loc[i])[0])
        z = (x - x.mean(axis=0)) / x.std(axis=0)
        design = np.column_stack([np.ones(SAMPLES), z, z[:, 0] ** 2, z[:, 1] ** 2, z[:, 0] * z[:, 1]])
        errors, parity = {}, {}
        for k, (label, i) in enumerate(zip(LABELS, ROWS)):
            coefficients = np.linalg.lstsq(design[~held], ln_tau[~held, k], rcond=None)[0]
            predicted = design @ coefficients
            errors[label] = float(np.max(np.abs(predicted[held] - ln_tau[held, k])) / u[i])
            parity[label] = (ln_tau[:, k], predicted)
            if label == "A":
                worst = np.flatnonzero(held)[np.argmax(np.abs(predicted[held] - ln_tau[held, k]))]
                detail = {"mean": x.mean(axis=0).tolist(), "std": x.std(axis=0).tolist(), "coefficients": coefficients.tolist(),
                          "worst_x": x[worst].tolist(), "worst_z": z[worst].tolist(), "worst_direct": float(ln_tau[worst, k]),
                          "worst_predicted": float(predicted[worst]), "u": float(u[i])}
        result[case] = {"A_detail": detail, "held_back_error_u": errors, "ln_tau_range_u": {
            label: float(np.ptp(ln_tau[:, k]) / u[i]) for k, (label, i) in enumerate(zip(LABELS, ROWS))}, "parity": parity}
    titles = {"box": "allowed box", "axis": "axis region", "ridge": "ridge region"}
    fig, axes = plt.subplots(1, len(result), figsize=(6.2 * len(result), 6.2), squeeze=False)
    for ax, case in zip(axes[0], result):
        direct, predicted = result[case]["parity"]["A"]
        ax.plot(direct[~held], predicted[~held], "o", color="#000000", ms=8, label="fitted")
        ax.plot(direct[held], predicted[held], "s", color=base.COLOURS["A"], ms=11, label="held back")
        span = [min(direct.min(), predicted.min()), max(direct.max(), predicted.max())]
        ax.plot(span, span, color="#7F7F7F", lw=2)
        ax.set_title(f"A, {titles[case]}", fontsize=20, loc="left")
        ax.set_xlabel("ln τ, direct")
        ax.set_ylabel("ln τ, quadratic")
        ax.legend(loc="upper left", frameon=False, fontsize=16)
    fig.tight_layout()
    fig.savefig(OUT / "fig_w_surrogate.png")
    plt.close(fig)
    for case in result:
        del result[case]["parity"]
    return result


def polytope(start, low, high, Vt, z_low, z_high):
    """Return A, b with A x <= b for the ridge region in the changes x: low <= x <= high and
    z_low <= Vt (x - start) / width <= z_high, with width = high - low."""
    directions = Vt / (high - low)[None, :]
    A = np.vstack([np.eye(len(start)), -np.eye(len(start)), directions, -directions])
    b = np.concatenate([high, -low, z_high + directions @ start, -(z_low + directions @ start)])
    return A, b


def ridge_regions(start, low, high, Vt, z_low, z_high):
    """Cut the z box to the range of z over the allowed box (as surrogate.ridge_frame does) and return it."""
    directions = Vt / (high - low)[None, :]
    box_low = np.minimum(directions * (low - start), directions * (high - start)).sum(axis=1)
    box_high = np.maximum(directions * (low - start), directions * (high - start)).sum(axis=1)
    return np.maximum(z_low, box_low), np.minimum(z_high, box_high)


def rejection_fraction(start, low, high, Vt, z_low, z_high, count, batch=100000):
    """Return the fraction of uniform points of the z box whose changes are inside the allowed box."""
    rng, inside, width = np.random.default_rng(4), 0, high - low
    for done in range(0, count, batch):
        z = z_low + rng.random((min(batch, count - done), len(start))) * (z_high - z_low)
        x = start + width * (z @ Vt)
        inside += int(np.all((x >= low) & (x <= high), axis=1).sum())
    return inside / count


def ridge_example(models, u, measurements, step, half, region_axis):
    """Return the numbers of the ridge-aligned region of Burke H2 in the example, and draw its figures. step is the
    start point (changes), half the increased uncertainty of A, B and C, region_axis the axis region."""
    import start_point as sp
    import surrogate as sg
    miss, S, low, high = models["Burke H2"]
    width = high - low
    m0, S3, u3 = miss[ROWS] + S[ROWS] @ step, S[ROWS], u[ROWS]
    r_margin = half / u3 - 1
    M = (S3 / u3[:, None]) * width[None, :]
    sources = pd.Series(measurements.source.to_numpy()[ROWS])
    Vt, singular, z_low, z_high = sp.ridge_region(m0, S3, u3, r_margin, sources, low - step, high - step)
    if Vt[0, 0] > 0:
        Vt = -Vt                                                       # the sign of a direction is free
        z_low, z_high = -z_high, -z_low
    directions_raw = Vt / width[None, :]
    b_ext = sp.b_extents(m0, S3, u3, r_margin, low - step, high - step, directions_raw)
    c_centre, c_cov = sp.gaussian_c(m0, S3, u3, sources, low - step, high - step)
    c_half = sp.C_QUANTILE_SIGMAS * np.sqrt(np.einsum("kj,jl,kl->k", directions_raw, c_cov, directions_raw))
    c_ext = np.column_stack([directions_raw @ c_centre - c_half, directions_raw @ c_centre + c_half])
    detail = {"misses_start": m0.tolist(), "lambda": np.maximum(1.0, np.abs(m0 / (u3 / 2))).tolist(),
              "precision": (np.linalg.inv(c_cov)).tolist(), "covariance": c_cov.tolist(), "c_centre": c_centre.tolist(),
              "b_ext": b_ext.tolist(), "c_ext": c_ext.tolist()}
    detail["widened"] = [z_low.tolist(), z_high.tolist()]
    box_range = ridge_regions(np.zeros(2), low - step, high - step, Vt, np.full(2, -np.inf), np.full(2, np.inf))
    detail["box_range"] = [box_range[0].tolist(), box_range[1].tolist()]
    z_low, z_high = ridge_regions(np.zeros(2), low - step, high - step, Vt, z_low, z_high)   # cut to the allowed box
    to_x = lambda z: step + width * (z @ Vt)
    A, b = polytope(np.zeros(2), low - step, high - step, Vt, z_low, z_high)
    A_x, b_x = A, b + A @ step                                         # the same region in the changes x
    grid = np.stack(np.meshgrid(np.linspace(low[0], high[0], 900), np.linspace(low[1], high[1], 900)), -1).reshape(-1, 2)
    in_ridge = np.all(grid @ A_x.T <= b_x, axis=1)
    in_axis = np.all((grid >= region_axis[:, 0]) & (grid <= region_axis[:, 1]), axis=1)
    fraction = rejection_fraction(np.zeros(2), low - step, high - step, Vt, z_low, z_high, 2 ** 16)
    # samples of the surrogate test: Sobol in the z box, kept inside the allowed box
    generator, kept = qmc.Sobol(d=2, scramble=True, seed=8), []
    while len(kept) < SAMPLES:
        for q in generator.random(64):
            x = to_x(z_low + q * (z_high - z_low))
            if np.all(x >= low) and np.all(x <= high) and len(kept) < SAMPLES:
                kept.append(x)
    ridge_samples = np.array(kept)
    # hit-and-run: six steps drawn by hand, and 300 samples of each sampler
    rng = np.random.default_rng(5)
    centre, radius = sg.chebyshev_centre(A_x, b_x)
    path, chords, p = [centre], [], centre.copy()
    scale = np.array([np.ptp(grid[in_ridge, 0]), np.ptp(grid[in_ridge, 1])]) / 2
    limits = ["a ≤ high", "b ≤ high", "a ≥ low", "b ≥ low", "z stiff ≤ high", "z sloppy ≤ high", "z stiff ≥ low", "z sloppy ≥ low"]
    for number in range(10):
        d = rng.standard_normal(2) * scale
        along, slack = A_x @ d, b_x - A_x @ p
        t_high, t_low = np.min(slack[along > 0] / along[along > 0]), np.max(slack[along < 0] / along[along < 0])
        if number == 0:
            t_each = np.where(along != 0, slack / np.where(along == 0, 1, along), np.nan)
            first = {"p": p.tolist(), "d": d.tolist(), "t_low": float(t_low), "t_high": float(t_high),
                     "limit_high": limits[int(np.nanargmin(np.where(along > 0, t_each, np.nan)))],
                     "limit_low": limits[int(np.nanargmax(np.where(along < 0, t_each, np.nan)))]}
        chords.append((p + t_low * d, p + t_high * d))
        t = rng.uniform(t_low, t_high)
        if number == 0:
            first.update({"t": float(t), "p_new": (p + t * d).tolist()})
        p = p + t * d
        path.append(p.copy())
    walk = sg.hit_and_run(A_x, b_x, 300, scale, seed=8)
    exact, generator = [], qmc.Sobol(d=2, scramble=True, seed=9)
    while len(exact) < 300:
        for q in generator.random(256):
            x = to_x(z_low + q * (z_high - z_low))
            if np.all(x >= low) and np.all(x <= high) and len(exact) < 300:
                exact.append(x)
    exact = np.array(exact)

    def frame(ax, zoom):
        a = np.linspace(zoom[0][0], zoom[1][0], 400)
        for label, i in zip(LABELS, ROWS):
            for edge in (-1, 1):
                ax.plot(a, (edge * half[LABELS.index(label)] - miss[i] - S[i, 0] * a) / S[i, 1],
                        color=base.COLOURS[label], lw=2.5, label=label if edge == -1 else None)
        ax.plot([low[0], high[0], high[0], low[0], low[0]], [low[1], low[1], high[1], high[1], low[1]], color="#000000", lw=4)
        ax.set_xlim(zoom[0][0], zoom[1][0]); ax.set_ylim(zoom[0][1], zoom[1][1])
        ax.set_xlabel("a = change of ln k0(Ar), H + O2 + M"); ax.set_ylabel("b = change of ln k, H + O2 -> O + OH")

    whole = ([low[0] - 0.05, low[1] - 0.05], [high[0] + 0.05, high[1] + 0.05])
    corners = np.array([to_x(np.array(c)) for c in ([z_low[0], z_low[1]], [z_high[0], z_low[1]], [z_high[0], z_high[1]],
                                                     [z_low[0], z_high[1]], [z_low[0], z_low[1]])])
    fig, ax = plt.subplots(figsize=(9, 7.6))
    frame(ax, whole)
    ax.plot(*step, "o", color="#000000", ms=12)
    for k, (colour, text) in enumerate((("#D00000", f"stiff: {singular[0]:.0f} u per width"),
                                         ("#0000D0", f"sloppy: {singular[1]:.1f} u per width"))):
        tip = step + 0.3 * width * Vt[k]
        if np.any(tip < low) or np.any(tip > high):
            tip = step - 0.3 * width * Vt[k]                       # the other sign of the direction stays in view
        ax.annotate("", tip, step, arrowprops=dict(arrowstyle="-|>", lw=4, color=colour, mutation_scale=30))
        ax.annotate(text, tip, xytext=(8, 8), textcoords="offset points", fontsize=18, color=colour,
                    bbox=dict(facecolor="white", edgecolor="none", pad=1))
    ax.legend(loc="upper left", frameon=False)
    fig.tight_layout(); fig.savefig(OUT / "fig_w_ridge_directions.png"); plt.close(fig)

    fig, ax = plt.subplots(figsize=(9, 7.6))
    frame(ax, whole)
    ga, gb = grid[:, 0].reshape(900, 900), grid[:, 1].reshape(900, 900)
    ax.contourf(ga, gb, in_ridge.reshape(900, 900).astype(float), levels=[0.5, 1.5], colors=["#000000"], alpha=0.35)
    ax.plot(corners[:, 0], corners[:, 1], color="#000000", lw=2, ls="--")
    r = region_axis
    ax.plot([r[0, 0], r[0, 1], r[0, 1], r[0, 0], r[0, 0]], [r[1, 0], r[1, 0], r[1, 1], r[1, 1], r[1, 0]], color="#0000D0",
            lw=3, ls=":", label="axis region")
    ax.legend(loc="upper left", frameon=False)
    fig.tight_layout(); fig.savefig(OUT / "fig_w_ridge_region.png"); plt.close(fig)

    zoom = ([grid[in_ridge, 0].min() - 0.08, grid[in_ridge, 1].min() - 0.08], [grid[in_ridge, 0].max() + 0.08, grid[in_ridge, 1].max() + 0.08])
    walked = np.array(path + [c for pair in chords for c in pair])
    pad = 0.6 * (walked.max(axis=0) - walked.min(axis=0)).max()
    near = ([walked[:, 0].min() - pad / 3, walked[:, 1].min() - pad / 3], [walked[:, 0].max() + pad / 3, walked[:, 1].max() + pad / 3])
    fig, ax = plt.subplots(figsize=(9, 7.6))
    ax.contourf(ga, gb, in_ridge.reshape(900, 900).astype(float), levels=[0.5, 1.5], colors=["#000000"], alpha=0.2)
    for k, ((c0, c1), p0, p1) in enumerate(zip(chords, path[:-1], path[1:]), start=1):
        ax.plot([c0[0], c1[0]], [c0[1], c1[1]], color="#7F7F7F", lw=2)
        ax.annotate("", p1, p0, arrowprops=dict(arrowstyle="-|>", lw=2.5, color="#0000D0", mutation_scale=22))
        ax.annotate(str(k), p1, xytext=(6, 6), textcoords="offset points", fontsize=18, color="#0000D0",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.5))
    ax.plot(*centre, "o", color="#D00000", ms=12)
    ax.annotate("start: Chebyshev centre", centre, xytext=(10, -26), textcoords="offset points", fontsize=17, color="#D00000",
                bbox=dict(facecolor="white", edgecolor="none", pad=1))
    ax.set_xlim(near[0][0], near[1][0]); ax.set_ylim(near[0][1], near[1][1])
    ax.set_xlabel("a = change of ln k0(Ar), H + O2 + M"); ax.set_ylabel("b = change of ln k, H + O2 -> O + OH")
    inset = ax.inset_axes([0.62, 0.05, 0.35, 0.35])
    inset.contourf(ga, gb, in_ridge.reshape(900, 900).astype(float), levels=[0.5, 1.5], colors=["#000000"], alpha=0.25)
    inset.plot([near[0][0], near[1][0], near[1][0], near[0][0], near[0][0]], [near[0][1], near[0][1], near[1][1], near[1][1], near[0][1]],
               color="#D00000", lw=2)
    inset.set_xlim(zoom[0][0], zoom[1][0]); inset.set_ylim(zoom[0][1], zoom[1][1]); inset.set_xticks([]); inset.set_yticks([])
    inset.set_title("whole region", fontsize=14)
    fig.tight_layout(); fig.savefig(OUT / "fig_w_hit_and_run.png"); plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(13, 6.2))
    for ax, points, title in zip(axes, (exact, walk), ("exact (rejection), 300", "hit-and-run, 300")):
        ax.contourf(ga, gb, in_ridge.reshape(900, 900).astype(float), levels=[0.5, 1.5], colors=["#000000"], alpha=0.15)
        ax.plot(points[:, 0], points[:, 1], ".", color="#0000D0" if "hit" in title else "#000000", ms=7)
        ax.set_xlim(zoom[0][0], zoom[1][0]); ax.set_ylim(zoom[0][1], zoom[1][1])
        ax.set_title(title, fontsize=20, loc="left"); ax.set_xlabel("a"); ax.set_ylabel("b")
    fig.tight_layout(); fig.savefig(OUT / "fig_w_samplers.png"); plt.close(fig)
    grid_marg = np.linspace(0, 1, 201)
    cdf = lambda v, j: np.searchsorted(np.sort(v[:, j]), low[j] + grid_marg * width[j]) / len(v)
    return {"M": M.tolist(), "singular": singular.tolist(), "Vt": Vt.tolist(), "z_low": z_low.tolist(), "z_high": z_high.tolist(),
            "share_ridge": float(in_ridge.mean()), "share_axis": float(in_axis.mean()), "kept_fraction_2": fraction,
            "detail": detail, "first_step": first, "A_rows": [list(map(float, r)) for r in A_x], "b_rows": b_x.tolist(),
            "chebyshev_radius": float(radius), "marginal_distance": float(max(np.max(np.abs(cdf(exact, j) - cdf(walk, j))) for j in range(2)))}, ridge_samples


def dimension_table(measurements, parameters):
    """Return the kept fraction of rejection in the ridge region of Burke H2 with 15 parameters (the step 8a laptop
    test) and with all active parameters (linear model of step 7), and the time of 300 hit-and-run samples."""
    import time
    import sensitivities as sens
    import start_point as sp
    import surrogate as sg
    u = measurements.uncertainty_2sigma.to_numpy()
    result = {}
    test = core.HERE / "results" / "start_point_test"
    exact = dict(float_precision="round_trip")
    if (test / "start_sensitivities_Burke_H2.npz").exists():
        increases = pd.read_csv(test / "increases.csv", index_col="row", **exact)
        own = pd.read_csv(test / "start_point.csv", **exact).query("mechanism == 'Burke H2'")
        v, lo, hi = own.start.to_numpy(), own.allowed_low.to_numpy(), own.allowed_high.to_numpy()
        S = np.load(test / "start_sensitivities_Burke_H2.npz")["S"]
        Vt, _, zl, zh = sp.ridge_region(increases["miss Burke H2"].to_numpy(), S, u,
                                        increases["increase_with_margin Burke H2"].to_numpy(), measurements.source, lo - v, hi - v)
        zl, zh = ridge_regions(np.zeros(len(v)), lo - v, hi - v, Vt, zl, zh)
        result["test"] = {"parameters": len(v), "kept_fraction": rejection_fraction(np.zeros(len(v)), lo - v, hi - v, Vt, zl, zh, 10 ** 6)}
    data = np.load(sens.OUT / "Burke_H2.npz")
    screening = pd.read_csv(sens.OUT / "Burke_H2_screening.csv")
    active = (screening.largest_linear_change > sens.ACTIVE_LIMIT).to_numpy()
    rows = screening.parameter_row.to_numpy()[active]
    S = np.nan_to_num(data["central"][active]).T
    step6 = pd.read_csv(core.HERE / "results" / "fit_test" / "Burke_H2.csv", index_col="row").loc[measurements.index]
    miss = np.log(step6.simulated_s / measurements.delay_s).to_numpy()
    published = parameters.loc[rows, "Burke H2"].to_numpy()
    lo, hi = parameters.allowed_low[rows].to_numpy() - published, parameters.allowed_high[rows].to_numpy() - published
    steps, r, _ = sp.linear_program([miss], [S], u, [lo], [hi], 10.0)
    x0 = steps[0]
    Vt, singular, zl, zh = sp.ridge_region(miss + S @ x0, S, u, r + (r > 0), measurements.source, lo - x0, hi - x0)
    zl, zh = ridge_regions(np.zeros(len(x0)), lo - x0, hi - x0, Vt, zl, zh)
    A, b = polytope(np.zeros(len(x0)), lo - x0, hi - x0, Vt, zl, zh)
    start = time.perf_counter()
    samples = sg.hit_and_run(A, b, 300, np.maximum((hi - lo) * (np.abs(Vt.T) @ (zh - zl)) / len(x0), 1e-12), seed=8)
    result["full"] = {"parameters": len(x0), "stiff_directions": int((singular > 1).sum()),
                      "kept_fraction": rejection_fraction(np.zeros(len(x0)), lo - x0, hi - x0, Vt, zl, zh, 10 ** 6),
                      "hit_and_run_seconds_300": time.perf_counter() - start,
                      "all_inside": bool(np.all(samples @ A.T <= b + 1e-9))}
    return result


def combine_figure(path, verified, credible, overlap, allowed):
    """Draw, for each parameter, the B range (thick) and the C 95 % interval (thin) of each mechanism in absolute ln k,
    the overlap of the B ranges (black) and the allowed range (grey)."""
    fig, axes = plt.subplots(2, 1, figsize=(10, 7.6))
    for k, (ax, title) in enumerate(zip(axes, ["ln k0(Ar), H + O2 + M, 1000 K", "ln k, H + O2 -> O + OH, 1000 K"])):
        ax.plot(allowed[k], [4, 4], color="#9F9F9F", lw=8, solid_capstyle="butt")
        ax.text(allowed[k][1] + 0.02, 4, "allowed", va="center", fontsize=20)
        for y, name in zip((3, 2, 1), NAMES):
            colour = MECHANISM_COLOURS[name]
            ax.plot(verified[name][k], [y + 0.12, y + 0.12], color=colour, lw=10, solid_capstyle="butt")
            ax.plot(credible[name][k], [y - 0.18, y - 0.18], color=colour, lw=3)
            ax.text(allowed[k][1] + 0.02, y, name.split()[0], va="center", fontsize=20, color=colour)
        if overlap is None:
            ax.text(allowed[k][0], 0, "overlap: empty", va="center", fontsize=20, fontweight="bold")
        else:
            ax.plot(overlap[k], [0, 0], color="#000000", lw=10, solid_capstyle="butt")
            ax.text(allowed[k][1] + 0.02, 0, "overlap (B)", va="center", fontsize=20)
        ax.set_ylim(-0.7, 4.6)
        ax.set_yticks([])
        ax.set_xlim(allowed[k][0] - 0.05, allowed[k][1] + 0.85)
        ax.set_title(title + "  (thick: B; thin: C 95 %)", fontsize=19, loc="left")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def mechanism_increase(miss, S, u, low, high):
    """Return the step and r (one per measurement) of one mechanism with the smallest sum of r such that
    |miss + S step| <= u (1 + r), inside its allowed box (start_point.py does this with direct simulation)."""
    count = len(ROWS)
    rows_ub, rhs = [], []
    for k, i in enumerate(ROWS):
        for sign in (1, -1):
            row = np.zeros(2 + count)
            row[:2], row[2 + k] = sign * S[i], -u[i]
            rows_ub.append(row)
            rhs.append(u[i] - sign * miss[i])
    x = linprog(np.r_[0, 0, np.ones(count)], A_ub=np.array(rows_ub), b_ub=np.array(rhs),
                bounds=list(zip(low, high)) + [(0, None)] * count, method="highs").x
    return x[:2], x[2:]


def main():
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    u = measurements.uncertainty_2sigma.to_numpy()
    models, published = {}, {}
    for name in NAMES:
        miss, S, low, high, pub, _ = base.linear_model(name, measurements, parameters)
        models[name], published[name] = (miss, S, low, high), pub
    numbers = {"labels": LABELS, "margin": MARGIN, "proven_widen": PROVEN_WIDEN}
    zoom_of = lambda x, pad: ([x[0] - pad, x[1] - pad], [x[0] + pad, x[1] + pad])

    # step 8a: the increase of each mechanism, the margin, the start points and the regions
    steps, u_minimal, u_with_margin, regions = {}, {}, {}, {}
    for key in ("increase", "increase_with_margin", "start", "start_misses_u", "region"):
        numbers[key] = {}
    for name in NAMES:
        miss, S, low, high = models[name]
        steps[name], r = mechanism_increase(miss, S, u, low, high)
        u_minimal[name] = u[ROWS] * (1 + r)
        u_with_margin[name] = u[ROWS] * (1 + r + MARGIN * (r > 0))
        numbers["increase"][name] = dict(zip(LABELS, r.tolist()))
        numbers["increase_with_margin"][name] = dict(zip(LABELS, (r + MARGIN * (r > 0)).tolist()))
        numbers["start"][name] = steps[name].tolist()
        numbers["start_misses_u"][name] = {l: float((miss[i] + S[i] @ steps[name]) / u[i]) for l, i in zip(LABELS, ROWS)}
        b_range, c_range, final = region(miss, S, u, u_with_margin[name], low, high, steps[name])
        regions[name] = final
        numbers["region"][name] = {"b": b_range.tolist(), "c": c_range.tolist(), "region": final.tolist(),
                                   "allowed": [[low[0], high[0]], [low[1], high[1]]]}
    gri, g = models["GRI-Mech 3.0"], "GRI-Mech 3.0"
    base.strip_figure(OUT / "fig_w_gri_conflict.png", *gri[:2], u, ROWS, gri[2], gri[3], LABELS)
    bands_figure(OUT / "fig_w_minimal.png", *gri[:2], u_minimal[g], gri[2], gri[3], zoom=zoom_of(steps[g], 0.25),
                 dashed=u[ROWS], markers=[(steps[g], ("o", "#000000", 14), "the one point")])
    bands_figure(OUT / "fig_w_margin.png", *gri[:2], u_with_margin[g], gri[2], gri[3], zoom=zoom_of(steps[g], 0.25),
                 fill=u_with_margin[g], dashed=u_minimal[g], markers=[(steps[g], ("o", "#000000", 12), None)])

    # steps 9B and 10B, and the direct simulation of the ends of 9B
    numbers["verified"], numbers["proven"], numbers["direct_ends"] = {}, {}, {}
    for name in NAMES:
        miss, S, low, high = models[name]
        half = u_with_margin[name]
        ends = base.ranges(miss, S, effective(u, half), ROWS, low, high)
        wider = base.ranges(miss, S, effective(u, half + PROVEN_WIDEN * u[ROWS]), ROWS, low, high)
        numbers["verified"][name] = {"ends": ends, "a": [ends["a_low"][0], ends["a_high"][0]],
                                     "b": [ends["b_low"][1], ends["b_high"][1]]}
        numbers["proven"][name] = {"a": [wider["a_low"][0], wider["a_high"][0]], "b": [wider["b_low"][1], wider["b_high"][1]]}
        model = simulate.Mechanism(name, parameters)
        direct = {}
        for key in ("a_low", "a_high", "b_low", "b_high"):
            point = parameters.loc[parameters[name].notna(), name].copy()
            point[base.ROW_A], point[base.ROW_B] = published[name] + np.array(ends[key])
            model.set_point(point)
            direct[key] = {l: {"linear": float((miss[i] + S[i] @ np.array(ends[key])) / w),
                               "direct": float(np.log(model.ignition_delay(measurements.loc[i])[0] / measurements.delay_s[i]) / w)}
                           for l, i, w in zip(LABELS, ROWS, half)}
        numbers["direct_ends"][name] = direct
    burke, bk = models["Burke H2"], "Burke H2"
    ends = numbers["verified"][bk]["ends"]
    centre = np.array([(ends["a_low"][0] + ends["a_high"][0]) / 2, (ends["b_low"][1] + ends["b_high"][1]) / 2])
    pad = max(ends["a_high"][0] - ends["a_low"][0], ends["b_high"][1] - ends["b_low"][1]) * 0.75 + 0.05
    zoom = zoom_of(centre, pad)
    worst = lambda key: max(abs(v["direct"]) for v in numbers["direct_ends"][bk][key].values())
    markers = [(ends[key], ("x", "#D00000", 20) if worst(key) > 1 else ("o", "#0000D0", 12), None)
               for key in ("a_low", "a_high", "b_low", "b_high")]
    bands_figure(OUT / "fig_w_burke_B.png", *burke[:2], u_with_margin[bk], burke[2], burke[3], zoom=zoom,
                 fill=u_with_margin[bk], markers=markers)
    bands_figure(OUT / "fig_w_proven.png", *burke[:2], u_with_margin[bk], burke[2], burke[3], zoom=zoom,
                 fill=u_with_margin[bk], outline=u_with_margin[bk] + PROVEN_WIDEN * u[ROWS])

    # step 8b: the ridge-aligned region, the samplers, and quadratic surrogates over the box and the two regions (Burke)
    numbers["ridge"], ridge_samples = ridge_example(models, u, measurements, steps[bk], u_with_margin[bk], regions[bk])
    numbers["dimensions"] = dimension_table(measurements, parameters)
    unit = 2 * qmc.Sobol(d=2, scramble=True, seed=8).random(SAMPLES) - 1
    box = np.column_stack([burke[2], burke[3]])
    in_frame = lambda r: (r[:, 0] + r[:, 1]) / 2 + (r[:, 1] - r[:, 0]) / 2 * unit
    numbers["surrogate"] = surrogate_test(parameters, measurements, {"box": in_frame(box), "axis": in_frame(regions[bk]),
                                                                     "ridge": ridge_samples})

    # step 9C: the posterior of each mechanism, and the likelihood of each measurement at the Burke start point
    m_start = burke[0][ROWS] + burke[1][ROWS] @ steps[bk]
    numbers["likelihood_at_start"] = {l: {"miss": float(mm), "u": float(uu), "lambda_hat": float(max(1.0, abs(mm) / (uu / 2))),
                                          "L_lambda_1": float(np.exp(-0.5 * (mm / (uu / 2)) ** 2) / (np.sqrt(2 * np.pi) * uu / 2)),
                                          "L_integrated": float(point_likelihood(mm, uu))}
                                      for l, mm, uu in zip(LABELS, m_start, u[ROWS])}
    numbers["posterior"] = {}
    for name in NAMES:
        miss, S, low, high = models[name]
        a, b, weight, intervals, lambdas = posterior(miss, S, u, low, high)
        numbers["posterior"][name] = {"a": intervals[0], "b": intervals[1], "lambda": lambdas,
                                      "a_absolute": (np.array(intervals[0]) + published[name][0]).tolist(),
                                      "b_absolute": (np.array(intervals[1]) + published[name][1]).tolist()}

    # step 11: the overlap of the B ranges and the C intervals
    absolute = {name: ([published[name][0] + v for v in numbers["verified"][name]["a"]],
                       [published[name][1] + v for v in numbers["verified"][name]["b"]]) for name in NAMES}
    overlap = ([max(v[0][0] for v in absolute.values()), min(v[0][1] for v in absolute.values())],
               [max(v[1][0] for v in absolute.values()), min(v[1][1] for v in absolute.values())])
    empty = overlap[0][0] > overlap[0][1] or overlap[1][0] > overlap[1][1]
    numbers["verified_absolute"] = absolute
    numbers["overlap"] = None if empty else {"a": overlap[0], "b": overlap[1]}
    numbers["published"] = {name: published[name].tolist() for name in NAMES}
    allowed = [parameters.loc[base.ROW_A, ["allowed_low", "allowed_high"]].tolist(),
               parameters.loc[base.ROW_B, ["allowed_low", "allowed_high"]].tolist()]
    credible = {name: (numbers["posterior"][name]["a_absolute"], numbers["posterior"][name]["b_absolute"]) for name in NAMES}
    combine_figure(OUT / "fig_w_combine.png", absolute, credible, None if empty else overlap, allowed)

    # for comparison only: one shared increase for all mechanisms (the plan uses one increase per mechanism)
    shared_steps, shared_r = shared_increase(models, u)
    half = u[ROWS] * (1 + shared_r + MARGIN * (shared_r > 0))
    numbers["shared"] = {"increase": dict(zip(LABELS, shared_r.tolist())), "ranges": {}}
    for name in NAMES:
        miss, S, low, high = models[name]
        e = base.ranges(miss, S, effective(u, half), ROWS, low, high)
        numbers["shared"]["ranges"][name] = {"a": [published[name][0] + e["a_low"][0], published[name][0] + e["a_high"][0]],
                                             "b": [published[name][1] + e["b_low"][1], published[name][1] + e["b_high"][1]]}

    test = core.HERE / "results" / "start_point_test" / "increases.csv"
    if test.exists():
        increases = pd.read_csv(test, float_precision="round_trip")
        if f"increase {NAMES[0]}" in increases.columns:
            numbers["step8a_test"] = {name: {"total": float(increases[f"increase {name}"].sum()),
                                             "points": int((increases[f"increase {name}"] > 0).sum())} for name in NAMES}
    (OUT / "workflow.json").write_text(json.dumps(numbers, indent=1))
    show = {k: numbers[k] for k in ("increase", "start", "region", "verified", "proven", "overlap", "surrogate", "shared")}
    for name in NAMES:
        show["verified"][name] = {k: v for k, v in show["verified"][name].items() if k != "ends"}
    print(json.dumps(show, indent=1))
    print("largest direct miss at an end (increased u):",
          {n: round(max(abs(v["direct"]) for e in numbers["direct_ends"][n].values() for v in e.values()), 2) for n in NAMES})


if __name__ == "__main__":
    main()
