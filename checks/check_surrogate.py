"""This is the check of step 8b: the quadratic surrogates of ln tau.

1. The code: fit() and evaluate() reproduce a known quadratic in a random subset of the variables within 1e-9. And
   hit_and_run() samples a known polytope (the unit cube cut by a slanted slab) uniformly: each of its marginal
   distributions differs from the one of exact rejection samples by at most SAMPLER_LIMIT (Kolmogorov-Smirnov).
2. Each sample has a simulation of every measurement, and each measurement has a surrogate.
3. At the start point of step 8a, which is inside the region but is not a sample, the surrogate gives the directly
   simulated delay of step 8a within HELD_BACK_LIMIT measurement uncertainties (2 sigma) at every measurement of the
   group.
4. On the held-back samples, the surrogate error is less than HELD_BACK_LIMIT measurement uncertainties at every
   measurement of the group. The check lists the measurements where it is larger.
The measurements outside the group do not limit a range, thus checks 3 and 4 do not use them; the check reports
their errors without a limit. It also reports the simulations with a status other than 'ok', and the samples that
fit every measurement of the group in direct simulation.
Run surrogate.py first. This check writes <out>/check.csv, one row per measurement and mechanism.
usage (from k_ranges): python -m checks.check_surrogate [--region DIR] [--out DIR]
       defaults: results/start_point and results/surrogate; the laptop test: --region results/start_point_test
       --out results/surrogate_test
"""
import argparse

import numpy as np
import pandas as pd

from minimal import core
from standard import start_point
from standard import surrogate

HELD_BACK_LIMIT = 0.1
SAMPLER_LIMIT = 0.05                     # Kolmogorov-Smirnov distance; with 4000 samples, noise alone gives about 0.03
CODE_LIMIT = 1e-9
WORST = 10


def check_code():
    """Fit a known quadratic in a random subset of 6 of 10 variables and return the largest error at new points."""
    rng = np.random.default_rng(1)
    variables, used = 10, np.zeros((1, 10), dtype=bool)
    used[0, rng.choice(variables, 6, replace=False)] = True
    columns = np.flatnonzero(used[0])
    c, b, A = 0.3, np.zeros(variables), np.zeros((variables, variables))
    b[columns] = rng.normal(size=6)
    block = rng.normal(size=(6, 6))
    A[np.ix_(columns, columns)] = block + block.T
    truth = lambda x: c + x @ b + np.einsum("sj,jk,sk->s", x, A, x)
    x = rng.uniform(-1, 1, (200, variables))
    held_back = np.arange(200) % 5 == 4
    fitted = surrogate.fit(x, truth(x)[:, None], np.zeros((200, 1), dtype=int), held_back, used)
    new = rng.uniform(-1, 1, (50, variables))
    return float(np.max(np.abs(surrogate.evaluate(*fitted[:3], new)[:, 0] - truth(new))))


def check_sampler():
    """Return the largest Kolmogorov-Smirnov distance between the marginals of hit-and-run and of exact rejection
    samples in the unit cube cut by the slab |v . (p - 0.5)| <= 0.1."""
    rng = np.random.default_rng(2)
    v = np.array([1.0, -1.0, 0.5]) / 1.5
    A = np.vstack([np.eye(3), -np.eye(3), v, -v])
    b = np.concatenate([np.ones(3), np.zeros(3), [0.1 + v @ np.full(3, 0.5), 0.1 - v @ np.full(3, 0.5)]])
    exact = rng.random((200000, 3))
    exact = exact[np.all(exact @ A.T <= b, axis=1)][:4000]
    walk = surrogate.hit_and_run(A, b, 4000, np.ones(3), seed=3)
    grid = np.linspace(0, 1, 201)
    cdf = lambda values: np.searchsorted(np.sort(values), grid) / len(values)
    return max(np.max(np.abs(cdf(exact[:, j]) - cdf(walk[:, j]))) for j in range(3))


def main(region_dir, out):
    error = check_code()
    distance = check_sampler()
    print(f"1. the code: largest error on a known quadratic {error:.1e} -> {'pass' if error <= CODE_LIMIT else 'FAIL'}; "
          f"hit-and-run against exact samples: largest marginal distance {distance:.3f} (limit {SAMPLER_LIMIT}) -> "
          f"{'pass' if distance <= SAMPLER_LIMIT else 'FAIL'}")
    measurements = pd.read_csv(core.MEASUREMENTS)
    uncertainty = measurements.uncertainty_2sigma.to_numpy()
    exact = dict(float_precision="round_trip")
    region = pd.read_csv(region_dir / "start_point.csv", **exact)
    group_table = pd.read_csv(region_dir / "group.csv", index_col="row", **exact)
    rows = []
    for name in core.MECHANISMS:
        stem = core.core_file(name).stem
        samples = np.load(out / f"{stem}_samples.npz")
        model = np.load(out / f"{stem}_surrogates.npz")
        x, ln_tau, status = samples["x"], samples["ln_tau"], samples["status"]
        done = (status >= 0).all(axis=1)
        have = np.isfinite(model["fit_error"])
        group = group_table[f"in_group {name}"].to_numpy()
        print(f"\n{name} (group of {int(group.sum())} measurements)"
              f"\n2. samples simulated {int(done.sum())} of {len(x)}; measurements with a surrogate "
              f"{int(have.sum())} of {len(have)} -> {'pass' if done.all() and have.all() else 'FAIL'}; "
              f"simulations not 'ok': {int((status[done] > 0).sum())} of {status[done].size}")

        own = region[region.mechanism == name].set_index("parameter_row").loc[model["parameter_rows"]]
        centre, half_width = model["centre"], model["half_width"]           # the frame of x: the allowed box
        start_x = ((own.start.to_numpy() - centre) / half_width)[None, :]
        ln_start = group_table[f"miss {name}"].to_numpy() + np.log(measurements.delay_s.to_numpy())
        at_start = surrogate.evaluate(model["c"], model["b"], model["A"], start_x)[0]
        start_error = np.abs(at_start - ln_start) / uncertainty
        worst_start = np.nanmax(start_error[group])
        print(f"3. at the start point, in the group: largest error {worst_start:.2f} measurement uncertainties "
              f"(limit {HELD_BACK_LIMIT}); above the limit at {int((start_error[group] > HELD_BACK_LIMIT).sum())} "
              f"measurements -> {'pass' if worst_start <= HELD_BACK_LIMIT else 'FAIL'}")

        held_back_error = model["held_back_error"] / uncertainty
        above = (held_back_error > HELD_BACK_LIMIT) & group
        print(f"4. on the held-back samples, in the group: largest error {np.nanmax(held_back_error[group]):.2f} "
              f"measurement uncertainties; above {HELD_BACK_LIMIT} at {int(above.sum())} of {int(group.sum())} "
              f"measurements -> {'pass' if not above.any() else 'FAIL'}; outside the group (reported): largest "
              f"{np.nanmax(held_back_error[~group]):.2f}, median {np.nanmedian(held_back_error[~group]):.3f}")
        table = measurements[["source", "temperature_K", "pressure_Pa", "signal_target", "signal_type"]].assign(
            mechanism=name, in_group=group, active_at_point=model["at_point"].sum(axis=1), samples_used=model["samples_used"],
            fit_error=model["fit_error"] / uncertainty, held_back_error=held_back_error,
            start_point_error=start_error)
        rows.append(table)
        if above.any():
            print(table[above].sort_values("held_back_error", ascending=False).head(WORST).round(3).to_string())
            print("   by source (measurements above the limit):", table[above].source.value_counts().to_dict())

        misses = np.abs(ln_tau[done][:, group] - np.log(measurements.delay_s.to_numpy())[None, group]) / uncertainty[group]
        worst_miss = np.max(misses, axis=1)
        print(f"   reported: samples that fit every measurement of the group in direct simulation: "
              f"{int((worst_miss <= 1).sum())} of {int(done.sum())}; the median largest miss {np.nanmedian(worst_miss):.2f} "
              f"measurement uncertainties")
    pd.concat(rows).to_csv(out / "check.csv", index_label="row")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--region", type=lambda path: core.HERE / path, default=start_point.OUT)
    parser.add_argument("--out", type=lambda path: core.HERE / path, default=surrogate.OUT)
    arguments = parser.parse_args()
    main(arguments.region, arguments.out)
