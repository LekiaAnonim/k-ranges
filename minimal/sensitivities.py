"""Step 7 calculates the sensitivity of each simulated delay to each parameter at the published point of a mechanism.

The sensitivity is S = d ln tau / d p, by central differences: (ln tau(p + h) - ln tau(p - h)) / 2h, with h = STEP_LN for ln k and the collider ratios and h = STEP_FCENT for F_cent. 

For one parameter and one point, linear_change is the change in the simulated delay, in measurement uncertainties (2 sigma) of that point, when only that parameter moves from one end of its allowed range to the other. 

It is a linear estimate from the slope S at the published point:
linear_change = S × (allowed_high − allowed_low) / uncertainty_2sigma
For one parameter, largest_linear_change is the largest |linear_change| over the points.
A parameter is active when largest_linear_change > ACTIVE_LIMIT.

The simulations run in fit_test.WORKERS processes, and each process loads each mechanism one time.
The later steps use active_rows (the active parameters of a mechanism) and forward_sensitivities (S by forward
differences, with the same steps h, at any point).
Run fit_test.py first. This step writes results/sensitivities/<mechanism>.npz (the parameters, the measurements, the
forward, backward and central sensitivities and linear_change) and <mechanism>_screening.csv, one row per parameter.
run (from k_ranges): python -m minimal.run JOB_FILE, with from_step: 7 and to_step: 7 in the job file
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from minimal import core
from minimal import fit_test
from minimal import job

OUT = core.RESULTS / "sensitivities"
STEP_LN = float(job.setting("sensitivities", "step_ln"))
STEP_FCENT = float(job.setting("sensitivities", "step_fcent"))
ACTIVE_LIMIT = float(job.setting("sensitivities", "active_limit"))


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


def active_rows(name, limit=ACTIVE_LIMIT):
    """Return the rows (of the parameters table) of the active parameters of a mechanism, in the order of this step:
    the parameters with largest_linear_change > limit."""
    screening = pd.read_csv(OUT / f"{core.core_file(name).stem}_screening.csv")
    return screening.parameter_row[screening.largest_linear_change > limit].to_numpy()


def forward_sensitivities(pool, name, point, rows, kinds, base, measurements):
    """Return S (measurements x parameters `rows`) by forward differences at a point, (ln tau(p + h) - ln tau(p)) / h;
    base is ln tau at the point."""
    steps = np.where(kinds == "F_cent", STEP_FCENT, STEP_LN)
    moved = []
    for row, step in zip(rows, steps):
        p = point.copy()
        p[row] += step
        moved.append(p)
    return ((fit_test.ln_delays(pool, name, moved, measurements) - base[None, :]) / steps[:, None]).T
