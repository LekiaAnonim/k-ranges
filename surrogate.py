"""Step 8b fits one quadratic surrogate of ln tau for each measurement in each mechanism.

The active parameters are the parameters of the region of step 8a. They move in that region, and the other
parameters stay at their published values. The region has one of two shapes (--region-shape):
- axis: the box of region.csv, one range for each parameter. Each active parameter has the coordinate
  x = (p - centre) / half_width of the region, thus x = -1 at region_low and x = +1 at region_high.
- ridge: the box of ridge_<mechanism>.npz in the directions z of start_point.ridge_region: narrow across the ridge of
  the data, long along it, and cut to the allowed box. Here x = (p - centre) / half_width of the allowed box. The
  ridge region is a convex polytope (A p <= b). Two samplers draw uniform samples in it (--sampler):
  - rejection: Sobol points in the z box (cut to the range of z over the allowed box); a point is kept only when its
    parameters are inside the allowed box. The kept fraction is reported.
  - hit-and-run: a random walk. From the current point, it takes a random direction (scaled by the width of the
    region along each parameter), finds where the line leaves the polytope on both sides, and jumps to a uniform
    point on that chord. It starts at the Chebyshev centre (the centre of the largest ball inside the polytope),
    leaves out BURN_IN_THINS * thin steps, and keeps every thin-th point (thin = THIN_PER_PARAMETER * the number of
    parameters). The fitted samples come from one chain (seed SEED) and the held-back samples from an independent
    chain (seed SEED + 1), so a held-back sample is not a near neighbour of a fitted one.
  With --sampler auto, a trial of 2^14 rejection points decides: hit-and-run when the kept fraction is below
  HIT_AND_RUN_BELOW, else rejection. Rejection keeps Sobol's even cover; hit-and-run works in any dimension.
The region is near the start point of step 8a, thus the samples stay away from the ignition regimes far from the
data. The quadratics are in x for both shapes, thus a measurement keeps its own active parameters.

The surrogate model of a measurement is fitted only to the parameters that are active at that point: their step-7
sensitivity times the width of the region along that parameter, divided by the measurement uncertainty, is more than
sensitivities.ACTIVE_LIMIT.

The samples are a scrambled Sobol sequence. 
Their number is SAMPLES_PER_TERM times the number of quadratic terms of the point with the most active parameters. 

We held back some of the samples so the surrogate model fit error is not based on the data it was fitted on. (HELD_BACK_EVERY-th)

Each sample is one simulation of every measurement.

Run start_point.py first. This step writes <out>/<mechanism>_samples.npz (x, ln tau and the status of each
simulation) and <out>/<mechanism>_surrogates.npz (the region, c, b, A, the fit error and the held-back error of each
measurement).
usage: python surrogate.py [MECHANISM ...] [--region DIR] [--region-shape axis|ridge] [--sampler auto|rejection|hit-and-run]
                           [--samples N] [--out DIR]
       defaults: every mechanism, the region of results/start_point, axis, all samples, DIR = results/surrogate
       test:     python surrogate.py --region results/start_point_test --out results/surrogate_test
                 python surrogate.py --region results/start_point_test --region-shape ridge --out results/surrogate_test_ridge
"""
import argparse
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.stats import qmc

import core
import fit_test
import parameter_space as space
import sensitivities as sens
import start_point

OUT = core.HERE / "results" / "surrogate"
SAMPLES_PER_TERM = 3
HELD_BACK_EVERY = 5                      # every 5th sample is held back: 20 % of the samples
BLOCK = 64
SEED = 8
STATUS_CODES = {"ok": 0, "extreme at the end": 1}
HIT_AND_RUN_BELOW = 1e-3                 # the kept fraction of rejection below which --sampler auto uses hit-and-run
THIN_PER_PARAMETER = 10
BURN_IN_THINS = 10


def quadratic_terms(count):
    """Return the number of terms of a full quadratic in count variables."""
    return (count + 1) * (count + 2) // 2


def features(x):
    """Return the columns of a full quadratic in the columns of x: 1, x_j, and x_j x_k for j <= k."""
    j, k = np.triu_indices(x.shape[1])
    return np.hstack([np.ones((len(x), 1)), x, x[:, j] * x[:, k]])


def active_sets(name, rows, widths, measurements):
    """Return, for each measurement, a boolean mask over the active parameters (rows of the parameters table): the
    parameters that are active at that point, |S| * width / uncertainty_2sigma > sensitivities.ACTIVE_LIMIT, with S
    of step 7 and the width of the region along each parameter."""
    data = np.load(sens.OUT / f"{core.core_file(name).stem}.npz")
    position = {row: j for j, row in enumerate(data["parameter_rows"])}
    S = np.nan_to_num(data["central"][[position[row] for row in rows]]).T                   # measurements x active
    return np.abs(S) * widths[None, :] / measurements.uncertainty_2sigma.to_numpy()[:, None] > sens.ACTIVE_LIMIT


def sobol(dimensions):
    """Return a scrambled Sobol generator (scipy warns when a count is not a power of 2; the warning is hidden)."""
    warnings.simplefilter("ignore")
    return qmc.Sobol(d=dimensions, scramble=True, seed=SEED)


def axis_frame(name, region_dir):
    """Return the active rows, the centre and half-width of x, the width of the region along each parameter, a
    function that gives the x of n samples, and the facts of the region to save."""
    region = pd.read_csv(region_dir / "region.csv", float_precision="round_trip")
    own = region[region.mechanism == name]
    low, high = own.region_low.to_numpy(), own.region_high.to_numpy()
    draw = lambda count: (2 * sobol(len(low)).random(count) - 1, 1.0,
                          np.arange(count) % HELD_BACK_EVERY == HELD_BACK_EVERY - 1)
    return own.parameter_row.to_numpy(), (low + high) / 2, (high - low) / 2, high - low, draw, {
        "region_low": low, "region_high": high, "sampler": "Sobol"}


def chebyshev_centre(A, b):
    """Return the centre of the largest ball inside {p: A p <= b} and its radius (one linear program)."""
    norms = np.linalg.norm(A, axis=1)
    result = linprog(np.r_[np.zeros(A.shape[1]), -1.0], A_ub=np.hstack([A, norms[:, None]]), b_ub=b,
                     bounds=[(None, None)] * A.shape[1] + [(0, None)], method="highs")
    return result.x[:-1], result.x[-1]


def hit_and_run(A, b, count, scale, seed):
    """Return count points that are close to uniform in the convex polytope {p: A p <= b}, by hit-and-run (see the
    module docstring). scale sets the length of the random direction along each coordinate."""
    rng = np.random.default_rng(seed)
    thin = THIN_PER_PARAMETER * A.shape[1]
    p, radius = chebyshev_centre(A, b)
    if radius <= 0:
        raise ValueError("the region has no interior")
    kept = []
    for step in range((BURN_IN_THINS + count) * thin):
        direction = rng.standard_normal(A.shape[1]) * scale
        along, slack = A @ direction, b - A @ p
        forward, backward = along > 1e-300, along < -1e-300
        t_high, t_low = np.min(slack[forward] / along[forward]), np.max(slack[backward] / along[backward])
        if t_high > t_low:
            p = p + rng.uniform(t_low, t_high) * direction
        if step >= BURN_IN_THINS * thin and (step + 1) % thin == 0:
            kept.append(p.copy())
    return np.array(kept[:count])


def ridge_frame(name, region_dir, sampler="auto"):
    """Return the same as axis_frame for the ridge-aligned region of step 8a; draw also returns the mask of the
    held-back samples."""
    ridge = np.load(region_dir / f"ridge_{core.core_file(name).stem}.npz")
    start, low, high, Vt = ridge["start"], ridge["allowed_low"], ridge["allowed_high"], ridge["Vt"]
    width = high - low
    directions = Vt / width[None, :]
    step_low, step_high = low - start, high - start
    box_low = np.minimum(directions * step_low, directions * step_high).sum(axis=1)   # z over the allowed box
    box_high = np.maximum(directions * step_low, directions * step_high).sum(axis=1)
    z_low, z_high = np.maximum(ridge["z_low"], box_low), np.minimum(ridge["z_high"], box_high)
    middle, spread = width * (Vt.T @ ((z_low + z_high) / 2)), width * (np.abs(Vt.T) @ ((z_high - z_low) / 2))
    widths = np.minimum(step_high, middle + spread) - np.maximum(step_low, middle - spread)
    centre, half = (low + high) / 2, (high - low) / 2
    n = len(start)
    A = np.vstack([np.eye(n), -np.eye(n), directions, -directions])
    b = np.concatenate([high, -low, z_high + directions @ start, -(z_low + directions @ start)])
    trial = start + width * ((z_low + sobol(n).random(2 ** 14) * (z_high - z_low)) @ Vt)
    trial_fraction = float(np.all((trial >= low) & (trial <= high), axis=1).mean())
    chosen = sampler if sampler != "auto" else ("hit-and-run" if trial_fraction < HIT_AND_RUN_BELOW else "rejection")

    def rejection(count):
        generator, kept, tried = sobol(n), [], 0
        while sum(len(k) for k in kept) < count:
            z = z_low + generator.random(2 ** 14) * (z_high - z_low)
            p = start + width * (z @ Vt)
            kept.append(p[np.all((p >= low) & (p <= high), axis=1)])
            tried += len(z)
        p = np.vstack(kept)[:count]
        return (p - centre) / half, count / tried, np.arange(count) % HELD_BACK_EVERY == HELD_BACK_EVERY - 1

    def walk(count):
        held = count // HELD_BACK_EVERY
        scale = np.maximum(widths, 1e-12) / n
        p = np.vstack([hit_and_run(A, b, count - held, scale, SEED), hit_and_run(A, b, held, scale, SEED + 1)])
        return (p - centre) / half, trial_fraction, np.arange(count) >= count - held

    return ridge["parameter_rows"], centre, half, widths, rejection if chosen == "rejection" else walk, {
        "start": start, "Vt": Vt, "z_low": z_low, "z_high": z_high, "sampler": chosen}


def simulate_samples(name, parameters, measurements, active_rows, centre, half_width, x, out, sample_limit=None):
    """Simulate the samples that are not yet in the samples file.
    The function returns ln tau and the
    status of each simulation (samples x measurements)."""
    path = out / f"{core.core_file(name).stem}_samples.npz"
    if path.exists():
        saved = np.load(path)
        if saved["x"].shape != x.shape or not np.array_equal(saved["x"], x):
            raise ValueError(f"{path} has other samples; remove it to start again")
        ln_tau, status = saved["ln_tau"], saved["status"]
    else:
        ln_tau = np.full((len(x), len(measurements)), np.nan)
        status = np.full((len(x), len(measurements)), -1, dtype=int)
    own = parameters[parameters[name].notna()]
    to_do = np.flatnonzero((status < 0).all(axis=1))[:sample_limit]
    with ProcessPoolExecutor(max_workers=fit_test.WORKERS) as pool:
        for block in np.array_split(to_do, max(1, int(np.ceil(len(to_do) / BLOCK)))):
            start = time.perf_counter()
            points = []
            for s in block:
                point = own[name].copy()
                point.loc[active_rows] = centre + half_width * x[s]
                points.append(point)
            for s, results in zip(block, pool.map(fit_test.simulate_rows, [name] * len(block), points,
                                                  [measurements] * len(block))):
                for r in results:
                    ln_tau[s, r["row"]] = np.log(r["simulated_s"])
                    status[s, r["row"]] = STATUS_CODES.get(r["status"], 2)
            temporary = path.with_suffix(".tmp.npz")
            np.savez_compressed(temporary, x=x, ln_tau=ln_tau, status=status)
            temporary.replace(path)
            done = int((status >= 0).all(axis=1).sum())
            print(f"  {name}: {done} of {len(x)} samples ({len(block)} in {time.perf_counter() - start:.0f} s)", flush=True)
    return ln_tau, status


def fit(x, ln_tau, status, held_back, at_point):
    """Fit the quadratic of each measurement on its active parameters. Return c, b, A, the largest fit error and the
    largest held-back error (ln tau) of each measurement, and the number of samples that each fit used."""
    count, active = len(at_point), x.shape[1]
    c, b, A = np.zeros(count), np.zeros((count, active)), np.zeros((count, active, active))
    fit_error, held_back_error, used = np.full(count, np.nan), np.full(count, np.nan), np.zeros(count, dtype=int)
    for i in range(count):
        columns = np.flatnonzero(at_point[i])
        usable = status[:, i] == 0
        train, test = usable & ~held_back, usable & held_back
        design = features(x[:, columns])
        if train.sum() < design.shape[1]:
            continue                                     # too few samples for this quadratic: no surrogate
        coefficients = np.linalg.lstsq(design[train], ln_tau[train, i], rcond=None)[0]
        c[i] = coefficients[0]
        b[i, columns] = coefficients[1:1 + len(columns)]
        j, k = np.triu_indices(len(columns))
        quadratic = coefficients[1 + len(columns):]
        A[i, columns[j], columns[k]] += np.where(j == k, quadratic, quadratic / 2)
        A[i, columns[k], columns[j]] += np.where(j == k, 0.0, quadratic / 2)
        fit_error[i] = np.max(np.abs(design[train] @ coefficients - ln_tau[train, i]))
        if test.any():
            held_back_error[i] = np.max(np.abs(design[test] @ coefficients - ln_tau[test, i]))
        used[i] = train.sum()
    return c, b, A, fit_error, held_back_error, used


def evaluate(c, b, A, x):
    """Return the surrogate ln tau (samples x measurements) at the coordinates x (samples x active parameters)."""
    return c[None, :] + x @ b.T + np.einsum("sj,ijk,sk->si", x, A, x)


def main(names, region_dir=start_point.OUT, shape="axis", sampler="auto", sample_limit=None, out=OUT):
    out.mkdir(parents=True, exist_ok=True)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    for name in names:
        frames = axis_frame(name, region_dir) if shape == "axis" else ridge_frame(name, region_dir, sampler)
        active_rows, centre, half_width, widths, draw, facts = frames
        at_point = active_sets(name, active_rows, widths, measurements)
        largest = int(at_point.sum(axis=1).max())
        count = SAMPLES_PER_TERM * quadratic_terms(largest)
        x, kept, held_back = draw(count)
        print(f"{name} ({shape} region, {facts['sampler']}): {len(active_rows)} active parameters, at most {largest} at "
              f"one point, median {int(np.median(at_point.sum(axis=1)))}; {count} samples ({int(held_back.sum())} held "
              f"back); kept fraction of rejection {kept:.2e}", flush=True)
        ln_tau, status = simulate_samples(name, parameters, measurements, active_rows, centre, half_width, x, out,
                                          sample_limit)
        done = (status >= 0).all(axis=1)
        c, b, A, fit_error, held_back_error, used = fit(x[done], ln_tau[done], status[done], held_back[done], at_point)
        np.savez_compressed(out / f"{core.core_file(name).stem}_surrogates.npz", parameter_rows=active_rows,
                            region_shape=shape, centre=centre, half_width=half_width, kept_fraction=kept,
                            at_point=at_point, c=c, b=b, A=A, fit_error=fit_error, held_back_error=held_back_error,
                            samples_used=used, **facts)
        in_uncertainties = held_back_error / measurements.uncertainty_2sigma.to_numpy()
        print(f"{name}: {int(done.sum())} samples simulated; surrogates for {int(np.isfinite(fit_error).sum())} of "
              f"{len(measurements)} measurements; largest held-back error {np.nanmax(in_uncertainties):.2f} measurement "
              f"uncertainties (2 sigma)", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mechanisms", nargs="*", default=list(core.MECHANISMS))
    parser.add_argument("--region", type=lambda path: core.HERE / path, default=start_point.OUT)
    parser.add_argument("--region-shape", choices=["axis", "ridge"], default="axis")
    parser.add_argument("--sampler", choices=["auto", "rejection", "hit-and-run"], default="auto")
    parser.add_argument("--samples", type=int, default=None)
    parser.add_argument("--out", type=lambda path: core.HERE / path, default=OUT)
    arguments = parser.parse_args()
    main(arguments.mechanisms, arguments.region, arguments.region_shape, arguments.sampler, arguments.samples,
         arguments.out)
