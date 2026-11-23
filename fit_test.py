"""Step 6 simulates all measurements at one point of the parameters in one mechanism and gives the miss of each delay.

The miss of a measurement is ln(simulated delay / measured delay). 
The measurement uncertainty of a point is uncertainty_2sigma = ln(1 + 2 sigma), with sigma given by the relative standard deviation of its delay in its data file.

The miss in uncertainties is miss / uncertainty_2sigma, and a measurement fits when |miss| <= uncertainty_2sigma. 

Run simulate.py first. This step writes results/fit_test/<mechanism>.csv, one row per measurement.
usage: python fit_test.py [MECHANISM ...]   (default: every mechanism, at its published point)
"""
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import core
import parameter_space as space
import simulate

OUT = core.HERE / "results" / "fit_test"
WORKERS = max(1, (os.cpu_count() or 2) - 2)

_loaded = {}                                       # the mechanisms of this process, loaded one time


def mechanism(name):
    """Return the mechanism of this process, loaded on the first call."""
    if name not in _loaded:
        _loaded[name] = simulate.Mechanism(name, pd.read_csv(space.OUT / "parameters.csv"))
    return _loaded[name]


def simulate_rows(name, point, rows):
    """Simulate the measurements rows (a DataFrame) at a point (None: published) and return one result per row."""
    model = mechanism(name)
    model.set_point(point)
    results = []
    for index, measurement in rows.iterrows():
        start = time.perf_counter()
        delay, status = model.ignition_delay(measurement)
        results.append({"row": index, "simulated_s": delay, "status": status,
                        "seconds": time.perf_counter() - start})
    return results


def misses(name, measurements, point=None, workers=WORKERS):
    """Return measurements with the simulated delay, the status, the miss (ln) and the miss in uncertainties of each,
    at a point of the parameters (None: the published point) in one mechanism."""
    chunks = np.array_split(measurements.index.to_numpy(), workers)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        parts = pool.map(simulate_rows, [name] * workers, [point] * workers,
                         [measurements.loc[chunk] for chunk in chunks])
        results = pd.DataFrame([r for part in parts for r in part]).set_index("row")
    table = measurements.join(results)
    table["miss"] = np.log(table.simulated_s / table.delay_s)
    table["miss_in_uncertainties"] = table.miss / table.uncertainty_2sigma
    table["fits"] = table.miss_in_uncertainties.abs() <= 1
    return table


def main(names):
    OUT.mkdir(parents=True, exist_ok=True)
    measurements = pd.read_csv(core.MEASUREMENTS)
    for name in names:
        start = time.perf_counter()
        table = misses(name, measurements)
        table.to_csv(OUT / f"{core.core_file(name).stem}.csv", index_label="row")
        ok = table.status == "ok"
        print(f"{name}: {len(table)} measurements in {time.perf_counter() - start:.0f} s "
              f"(one simulation: median {table.seconds.median() * 1e3:.0f} ms, 95 % {table.seconds.quantile(0.95) * 1e3:.0f} ms); "
              f"status {table.status.value_counts().to_dict()}; fit {int(table.fits.sum())} of {int(ok.sum())} "
              f"({table.fits.sum() / ok.sum():.0%}); median |miss| "
              f"{table.miss_in_uncertainties.abs().median():.2f} uncertainties (2 sigma)", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] or list(core.MECHANISMS))
