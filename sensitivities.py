"""Step 7 calculates the sensitivity of each simulated delay to each parameter at the published point of a mechanism.

The sensitivity is S = d ln tau / d p, by central differences: (ln tau(p + h) - ln tau(p - h)) / 2h, with h = STEP_LN for ln k and the collider ratios and h = STEP_FCENT for F_cent. 

For one parameter and one point, linear_change is the change in the simulated delay, in measurement uncertainties (2 sigma) of that point, when only that parameter moves from one end of its allowed range to the other. 

It is a linear estimate from the slope S at the published point:
linear_change = S × (allowed_high − allowed_low) / uncertainty_2sigma
For one parameter, largest_linear_change is the largest |linear_change| over the points.
A parameter is active when largest_linear_change > ACTIVE_LIMIT.

The simulations run in fit_test.WORKERS processes, and each process loads each mechanism one time.
Run fit_test.py first. This step writes results/sensitivities/<mechanism>.npz (the parameters, the measurements, the
forward, backward and central sensitivities and linear_change) and <mechanism>_screening.csv, one row per parameter.
usage: python sensitivities.py [MECHANISM ...]   (default: every mechanism)
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import core
import fit_test
import parameter_space as space

OUT = core.HERE / "results" / "sensitivities"
STEP_LN = 0.05
STEP_FCENT = 0.02
ACTIVE_LIMIT = 0.1


def perturbed_delays(name, parameters, measurements, workers=fit_test.WORKERS):
    """Return the delays (parameters x measurements) with each parameter moved by +h and by -h, the status of each simulation, and the time of each simulation."""
    own = parameters[parameters[name].notna()]
    steps = np.where(own.kind == "F_cent", STEP_FCENT, STEP_LN)
    chunks = np.array_split(measurements.index.to_numpy(), workers)
    tasks = []
    for j, (index, step) in enumerate(zip(own.index, steps)):
        for sign in (+1, -1):
            point = own[name].copy()
            point[index] += sign * step
            tasks += [(j, sign, point, measurements.loc[chunk]) for chunk in chunks]
    delays = {+1: np.full((len(own), len(measurements)), np.nan), -1: np.full((len(own), len(measurements)), np.nan)}
    status, seconds = [], []
    position = {row: i for i, row in enumerate(measurements.index)}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results = pool.map(fit_test.simulate_rows, [name] * len(tasks), [t[2] for t in tasks], [t[3] for t in tasks])
        for (j, sign, _, _), part in zip(tasks, results):
            for r in part:
                delays[sign][j, position[r["row"]]] = r["simulated_s"]
                status.append(r["status"])
                seconds.append(r["seconds"])
    return own, steps, delays, pd.Series(status).value_counts().to_dict(), np.array(seconds)


def main(names):
    OUT.mkdir(parents=True, exist_ok=True)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    for name in names:
        start = time.perf_counter()
        base = pd.read_csv(fit_test.OUT / f"{core.core_file(name).stem}.csv", index_col="row").loc[measurements.index]
        own, steps, delays, status, seconds = perturbed_delays(name, parameters, measurements)
        ln_base = np.log(base.simulated_s.to_numpy())
        forward = (np.log(delays[+1]) - ln_base) / steps[:, None]
        backward = (ln_base - np.log(delays[-1])) / steps[:, None]
        central = (np.log(delays[+1]) - np.log(delays[-1])) / (2 * steps[:, None])
        width = (own.allowed_high - own.allowed_low).to_numpy()
        linear_change = central * width[:, None] / measurements.uncertainty_2sigma.to_numpy()[None, :]
        largest_linear_change = np.nanmax(np.abs(linear_change), axis=1)
        stem = core.core_file(name).stem
        np.savez_compressed(OUT / f"{stem}.npz", parameter_rows=own.index.to_numpy(), measurement_rows=measurements.index.to_numpy(),
                            steps=steps, forward=forward, backward=backward, central=central, linear_change=linear_change,
                            seconds=seconds)
        own.assign(largest_linear_change=largest_linear_change, active=largest_linear_change > ACTIVE_LIMIT,
                   point_of_largest_change=np.nanargmax(np.abs(linear_change), axis=1))[
            ["key", "kind", "anchor_K", "allowed_low", "allowed_high", "largest_linear_change", "active",
             "point_of_largest_change"]
        ].to_csv(OUT / f"{stem}_screening.csv", index_label="parameter_row")
        singular = np.linalg.svd(np.nan_to_num(linear_change), compute_uv=False)
        print(f"{name}: {len(own)} parameters x {len(measurements)} measurements in {time.perf_counter() - start:.0f} s "
              f"(one simulation: median {np.median(seconds) * 1e3:.0f} ms, mean {seconds.mean() * 1e3:.0f} ms); status {status}; "
              f"active (largest_linear_change > {ACTIVE_LIMIT}): {int((largest_linear_change > ACTIVE_LIMIT).sum())}; largest singular values "
              f"{np.round(singular[:8], 1).tolist()}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] or list(core.MECHANISMS))
