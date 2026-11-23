"""This script computes the numbers and draws the figures of the hand-worked example deck (build_hand_example.js).

The example is the workflow on a small part of the problem: two parameters (ln k0(Ar) of H + O2 + M and ln k of
H + O2 <=> O + OH, both at the 1000 K anchor), three measurements (Naumann 2011 at 1005 K, Skinner 1965 at 1075 K and
Fujimoto 1967 at 1060 K), and the other parameters at their published values. The surrogate is the linear one of
step 7 (ln tau = published ln tau + S_a a + S_b b), so each measurement gives a strip in the plane of the two changes.
Every number comes from the result files of steps 1 to 7. The two ends of the Burke range are simulated directly with
simulate.py. The full-data numbers at the end come from the same linear model with all parameters and all
measurements.
This script writes deck/hand_example/numbers.json and the figures fig_*.png.
usage: python hand_example_numbers.py   (from k_ranges/deck)
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import core                                          # noqa: E402
import parameter_space as space                      # noqa: E402
import simulate                                      # noqa: E402

OUT = HERE / "hand_example"
ROW_A, ROW_B = 25, 35                                # parameters.csv rows: ln k0(Ar) of H + O2 + M, ln k of H + O2 <=> O + OH
MEASUREMENTS = {"A": 262, "B": 542, "C": 214}        # rows of results/measurements.csv
CONFLICT = 321                                       # Naumann 2011 at 2136 K: the point that cannot fit with a and b
COLOURS = {"A": "#D00000", "B": "#0000D0", "C": "#008000"}
plt.rcParams.update({"font.size": 20, "axes.linewidth": 2, "lines.linewidth": 3, "savefig.dpi": 200,
                     "figure.facecolor": "white", "axes.facecolor": "white", "font.family": "Arial"})


def linear_model(name, measurements, parameters):
    """Return the published miss, the sensitivities S (measurements x [a, b]) and the box of [a, b] (as changes from
    the published values) of one mechanism, from steps 4, 6 and 7."""
    stem = core.core_file(name).stem
    data = np.load(core.HERE / "results" / "sensitivities" / f"{stem}.npz")
    position = {row: j for j, row in enumerate(data["parameter_rows"])}
    step6 = pd.read_csv(core.HERE / "results" / "fit_test" / f"{stem}.csv", index_col="row")
    miss = np.log(step6.simulated_s / measurements.delay_s).to_numpy()
    S = data["central"][[position[ROW_A], position[ROW_B]]].T
    published = parameters.loc[[ROW_A, ROW_B], name].to_numpy()
    low = parameters.loc[[ROW_A, ROW_B], "allowed_low"].to_numpy() - published
    high = parameters.loc[[ROW_A, ROW_B], "allowed_high"].to_numpy() - published
    return miss, S, low, high, published, step6.simulated_s.to_numpy()


def ranges(miss, S, u, rows, low, high, widen=0.0):
    """Return the lowest and highest a and b with |miss + S.x| <= u (1 + widen) for the rows, inside the box, and the
    corner point of each end. Return None when no point fits."""
    A = S[rows]
    limit = u[rows] * (1 + widen)
    a_ub, b_ub = np.vstack([A, -A]), np.concatenate([limit - miss[rows], limit + miss[rows]])
    ends = {}
    for k, name in enumerate("ab"):
        for sign, end in ((1, "low"), (-1, "high")):
            c = np.zeros(2)
            c[k] = sign
            result = linprog(c, A_ub=a_ub, b_ub=b_ub, bounds=list(zip(low, high)), method="highs")
            if not result.success:
                return None
            ends[f"{name}_{end}"] = result.x.tolist()
    return ends


def best_largest_miss(miss, S, u, rows, low, high):
    """Return the smallest largest |miss| / u over the rows inside the box, and the misses at that point."""
    A, m, w = S[rows], miss[rows], u[rows]
    result = linprog([0, 0, 1], A_ub=np.vstack([np.c_[A, -w], np.c_[-A, -w]]), b_ub=np.r_[-m, m],
                     bounds=list(zip(low, high)) + [(0, None)], method="highs")
    return {"value": float(result.x[2]), "point": result.x[:2].tolist(),
            "misses": ((m + A @ result.x[:2]) / w).tolist()}


def polygon(miss, S, u, rows, low, high, widen=0.0, grid=1601):
    """Return a mask of the fitting points on a grid of the box (for the figures)."""
    a, b = np.meshgrid(np.linspace(low[0], high[0], grid), np.linspace(low[1], high[1], grid))
    inside = np.ones_like(a, dtype=bool)
    for i in rows:
        inside &= np.abs(miss[i] + S[i, 0] * a + S[i, 1] * b) <= u[i] * (1 + widen)
    return a, b, inside


def strip_figure(path, miss, S, u, rows, low, high, labels, zoom=None, ends=None, direct=None, widen=None):
    """Draw the strips of the measurements in the plane of the changes a and b."""
    fig, ax = plt.subplots(figsize=(9, 7.6))
    lo, hi = (low, high) if zoom is None else zoom
    a = np.linspace(lo[0], hi[0], 400)
    for label, i in zip(labels, rows):
        for edge in (-1, 1):
            b = (edge * u[i] - miss[i] - S[i, 0] * a) / S[i, 1]
            ax.plot(a, b, color=COLOURS[label], lw=3, label=f"{label}" if edge == -1 else None)
            if widen is not None:
                b = (edge * u[i] * (1 + widen) - miss[i] - S[i, 0] * a) / S[i, 1]
                ax.plot(a, b, color=COLOURS[label], lw=2, ls="--")
    ga, gb, inside = polygon(miss, S, u, rows, lo, hi)
    ax.contourf(ga, gb, inside.astype(float), levels=[0.5, 1.5], colors=["#000000"], alpha=0.35)
    if widen is not None:
        ga, gb, outer = polygon(miss, S, u, rows, lo, hi, widen)
        ax.contour(ga, gb, outer.astype(float), levels=[0.5], colors=["#000000"], linewidths=2, linestyles="--")
    if zoom is None:
        ax.plot([low[0], high[0], high[0], low[0], low[0]], [low[1], low[1], high[1], high[1], low[1]], color="black", lw=3)
    if ends is not None:
        for key in ("a_low", "a_high"):
            x = ends[key]
            ax.plot(*x, "o", color="black", ms=12)
            ax.annotate("low end" if key == "a_low" else "high end", x, xytext=(14, -34) if key == "a_low" else (-80, 12),
                        textcoords="offset points", fontsize=20,
                        bbox=dict(facecolor="white", edgecolor="none", pad=1))
    if direct is not None:
        for x, miss_a in direct:
            ax.plot(*x, "x", color=COLOURS["A"], ms=22, mew=5)
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    ax.set_xlabel("a = change of ln k0(Ar), H + O2 + M")
    ax.set_ylabel("b = change of ln k, H + O2 -> O + OH")
    ax.legend(loc="upper left", frameon=False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def anchor_figure(path, anchors):
    """Draw the change of ln k(T) that moves the 1000 K anchor by 0.3 and the other anchors by 0."""
    d_alpha, d_n, d_eps = space.arrhenius_offset(anchors, np.array([0.3, 0.0, 0.0]))
    t = np.linspace(900, 2700, 400)
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.axhline(0, color="black", lw=1)
    ax.plot(t, d_alpha + d_n * np.log(t) - d_eps / t, color="black")
    ax.plot(anchors, [0.3, 0, 0], "o", color=COLOURS["A"], ms=14)
    ax.set_xlabel("T (K)")
    ax.set_ylabel("change of ln k")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return float(d_alpha), float(d_n), float(d_eps)


def overlap_figure(path, by_mechanism, overlap, no_range):
    """Draw the range of a and of b (absolute ln) in each mechanism and their overlap. A mechanism without a range is
    drawn as text, and then the overlap is empty."""
    fig, axes = plt.subplots(2, 1, figsize=(10, 8))
    for ax, (k, title) in zip(axes, enumerate(["ln k0(Ar), H + O2 + M, 1000 K", "ln k, H + O2 -> O + OH, 1000 K"])):
        names = list(by_mechanism) + no_range
        left = min(v[k][0] for v in by_mechanism.values())
        for y, name in enumerate(reversed(names)):
            if name in no_range:
                ax.text(left, y, f"{name}: no point fits A, B and C", va="center", fontsize=20, color="#D00000")
                continue
            low, high = by_mechanism[name][k]
            ax.plot([low, high], [y, y], color="#0000D0", lw=10, solid_capstyle="butt")
            ax.text(high + 0.01, y, name, va="center", fontsize=20)
        if overlap is None:
            ax.text(left, -1.2, "overlap of all three: empty", va="center", fontsize=20, fontweight="bold")
        else:
            low, high = overlap[k]
            ax.plot([low, high], [-1.2, -1.2], color="black", lw=10, solid_capstyle="butt")
            ax.text(high + 0.01, -1.2, "overlap", va="center", fontsize=16)
        ax.set_ylim(-2, len(names))
        ax.set_yticks([])
        ax.set_title(title, fontsize=20, loc="left")
        right = max(v[k][1] for v in by_mechanism.values())
        ax.set_xlim(left - 0.03, right + 0.2)
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def full_data(name, measurements, parameters):
    """Return the linear best largest miss (all parameters, all measurements) and the points that need a wider
    uncertainty, by the smallest total widening."""
    stem = core.core_file(name).stem
    data = np.load(core.HERE / "results" / "sensitivities" / f"{stem}.npz")
    S = np.nan_to_num(data["central"]).T
    own = parameters.loc[data["parameter_rows"]]
    low, high = (own.allowed_low - own[name]).to_numpy(), (own.allowed_high - own[name]).to_numpy()
    step6 = pd.read_csv(core.HERE / "results" / "fit_test" / f"{stem}.csv", index_col="row")
    miss = np.log(step6.simulated_s / measurements.delay_s).to_numpy()
    u = measurements.uncertainty_2sigma.to_numpy()
    count, n = S.shape
    a_ub = np.vstack([np.hstack([S, -u[:, None]]), np.hstack([-S, -u[:, None]])])
    best = linprog(np.r_[np.zeros(n), 1], A_ub=a_ub, b_ub=np.concatenate([-miss, miss]),
                   bounds=list(zip(low, high)) + [(0, None)], method="highs")
    a_ub = np.vstack([np.hstack([S, -np.diag(u)]), np.hstack([-S, -np.diag(u)])])
    widening = linprog(np.r_[np.zeros(n), np.ones(count)], A_ub=a_ub, b_ub=np.concatenate([u - miss, u + miss]),
                       bounds=list(zip(low, high)) + [(0, None)] * count, method="highs")
    r = widening.x[n:]
    return {"best_largest_miss": float(best.x[n]), "points_widened": int((r > 1e-6).sum()),
            "total_widening": float(r.sum()), "points": count, "parameters": n}


def main():
    OUT.mkdir(exist_ok=True)
    measurements = pd.read_csv(core.MEASUREMENTS)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    u = measurements.uncertainty_2sigma.to_numpy()
    rows = list(MEASUREMENTS.values())
    labels = list(MEASUREMENTS)
    numbers = {"measurements": {}, "parameters": {}, "mechanisms": {}}

    for label, i in MEASUREMENTS.items():
        m = measurements.loc[i]
        numbers["measurements"][label] = {
            "row": i, "source": m.source.replace("_", " "), "T_K": float(m.temperature_K), "P_bar": float(m.pressure_Pa / 1e5),
            "mixture": json.loads(m.mixture), "signal": f"{m.signal_target} {m.signal_type}", "tau_s": float(m.delay_s),
            "sigma": float(m.sigma_relative), "u": float(u[i])}
    for name_of, row in (("a", ROW_A), ("b", ROW_B)):
        p = parameters.loc[row]
        numbers["parameters"][name_of] = {"key": p.key, "kind": p.kind, "anchor_K": float(p.anchor_K), "units": p.units,
                                          **{n: float(p[n]) for n in core.MECHANISMS},
                                          "rule_low": float(p.rule_low), "rule_high": float(p.rule_high),
                                          "nagy_low": None if pd.isna(p.nagy_low) else float(p.nagy_low),
                                          "nagy_high": None if pd.isna(p.nagy_high) else float(p.nagy_high),
                                          "allowed_low": float(p.allowed_low), "allowed_high": float(p.allowed_high)}

    by_mechanism = {}
    for name in core.MECHANISMS:
        miss, S, low, high, published, simulated = linear_model(name, measurements, parameters)
        ends = ranges(miss, S, u, rows, low, high)
        entry = {"box_low": low.tolist(), "box_high": high.tolist(), "published": published.tolist(),
                 "miss": {l: float(miss[i]) for l, i in MEASUREMENTS.items()},
                 "tau_sim_s": {l: float(simulated[i]) for l, i in MEASUREMENTS.items()},
                 "S": {l: S[i].tolist() for l, i in MEASUREMENTS.items()}, "ends": ends}
        if ends is None:
            entry["best_largest_miss"] = best_largest_miss(miss, S, u, rows, low, high)
        else:
            entry["range_a"] = [ends["a_low"][0], ends["a_high"][0]]
            entry["range_b"] = [ends["b_low"][1], ends["b_high"][1]]
            by_mechanism[name] = ([published[0] + ends["a_low"][0], published[0] + ends["a_high"][0]],
                                  [published[1] + ends["b_low"][1], published[1] + ends["b_high"][1]])
        numbers["mechanisms"][name] = entry

    burke = "Burke H2"
    miss, S, low, high, published, _ = linear_model(burke, measurements, parameters)
    stem = core.core_file(burke).stem
    data = np.load(core.HERE / "results" / "sensitivities" / f"{stem}.npz")
    position = {row: j for j, row in enumerate(data["parameter_rows"])}
    j = position[ROW_A]
    numbers["burke_A_forward_backward"] = [float(data["forward"][j, MEASUREMENTS["A"]]),
                                           float(data["backward"][j, MEASUREMENTS["A"]])]
    # the delays behind the central difference at A: ln tau(+h) = ln tau + h forward, ln tau(-h) = ln tau - h backward
    ln_tau0 = float(np.log(pd.read_csv(core.HERE / "results" / "fit_test" / f"{stem}.csv", index_col="row").simulated_s[MEASUREMENTS["A"]]))
    numbers["S_detail_A"] = {}
    for label, row in (("a", ROW_A), ("b", ROW_B)):
        k = position[row]
        h = float(data["steps"][k])
        numbers["S_detail_A"][label] = {"h": h, "tau0": float(np.exp(ln_tau0)),
                                        "tau_plus": float(np.exp(ln_tau0 + h * data["forward"][k, MEASUREMENTS["A"]])),
                                        "tau_minus": float(np.exp(ln_tau0 - h * data["backward"][k, MEASUREMENTS["A"]]))}
    width = parameters.loc[ROW_A, "allowed_high"] - parameters.loc[ROW_A, "allowed_low"]
    numbers["linear_change_a_at_A"] = float(S[MEASUREMENTS["A"], 0] * width / u[MEASUREMENTS["A"]])
    numbers["width_a"] = float(width)

    ends = numbers["mechanisms"][burke]["ends"]
    model = simulate.Mechanism(burke, parameters)
    direct = []
    for key in ("a_low", "a_high"):
        point = parameters.loc[parameters[burke].notna(), burke].copy()
        point[ROW_A] += ends[key][0]
        point[ROW_B] += ends[key][1]
        model.set_point(point)
        result = {}
        for label, i in MEASUREMENTS.items():
            delay, status = model.ignition_delay(measurements.loc[i])
            result[label] = {"linear": float((miss[i] + S[i] @ np.array(ends[key])) / u[i]),
                             "direct": float(np.log(delay / measurements.delay_s[i]) / u[i]), "status": status}
        direct.append((ends[key], result))
    numbers["burke_direct_ends"] = {"low": direct[0][1], "high": direct[1][1]}

    widen = 0.1
    numbers["proven_widen"] = widen
    numbers["proven_ends"] = ranges(miss, S, u, rows, low, high, widen)

    # The overlap must lie inside the range of every mechanism; a mechanism without a range makes it empty. The
    # overlap of the mechanisms that have a range is kept separately for the slide.
    no_range = [name for name in core.MECHANISMS if name not in by_mechanism]
    pair = ([max(v[0][0] for v in by_mechanism.values()), min(v[0][1] for v in by_mechanism.values())],
            [max(v[1][0] for v in by_mechanism.values()), min(v[1][1] for v in by_mechanism.values())])
    numbers["overlap_of_mechanisms_with_a_range"] = {"mechanisms": list(by_mechanism), "a": pair[0], "b": pair[1]}
    numbers["overlap_all"] = None if no_range else {"a": pair[0], "b": pair[1]}
    numbers["by_mechanism_absolute"] = by_mechanism
    overlap_figure(OUT / "fig_overlap.png", by_mechanism, None if no_range else pair, no_range)

    i = CONFLICT
    m = measurements.loc[i]
    edge = -u[i] if miss[i] < 0 else u[i]             # the nearest edge of the band that the miss must reach
    numbers["conflict"] = {"source": m.source.replace("_", " "), "T_K": float(m.temperature_K), "miss": float(miss[i]),
                           "u": float(u[i]), "S": S[i].tolist(), "b_needed": float((edge - miss[i]) / S[i, 1])}
    numbers["full_data"] = {name: full_data(name, measurements, parameters) for name in core.MECHANISMS}

    anchors = np.sort(parameters.anchor_K.round(6).unique())
    numbers["anchors"] = anchors.tolist()
    numbers["anchor_change"] = dict(zip(["d_alpha", "d_n", "d_eps"], anchor_figure(OUT / "fig_anchor_change.png", anchors)))

    strip_figure(OUT / "fig_strip_A.png", miss, S, u, rows[:1], low, high, labels[:1])
    strip_figure(OUT / "fig_strips.png", miss, S, u, rows, low, high, labels, ends=ends)
    zoom = ([ends["a_low"][0] - 0.12, ends["b_low"][1] - 0.12], [ends["a_high"][0] + 0.12, ends["b_high"][1] + 0.12])
    strip_figure(OUT / "fig_direct.png", miss, S, u, rows, low, high, labels, zoom=zoom, ends=ends,
                 direct=[(x, r["A"]["direct"]) for x, r in direct])
    strip_figure(OUT / "fig_proven.png", miss, S, u, rows, low, high, labels, zoom=zoom, ends=ends, widen=widen)
    (OUT / "numbers.json").write_text(json.dumps(numbers, indent=1))
    print(json.dumps({k: numbers[k] for k in ("overlap_all", "overlap_of_mechanisms_with_a_range", "proven_ends", "conflict", "full_data",
                                              "burke_direct_ends", "anchor_change") if k in numbers}, indent=1))
    for name, entry in numbers["mechanisms"].items():
        print(name, "range a", entry.get("range_a"), "range b", entry.get("range_b"))


if __name__ == "__main__":
    main()
