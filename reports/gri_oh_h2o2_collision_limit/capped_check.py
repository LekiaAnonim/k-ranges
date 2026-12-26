"""Simulate the GRI-Mech 3.0 group of the physical run at each verified point, with the published rate constant of
OH + H2O2 -> H2O + HO2 and with the same rate constant capped at the collision rate constant Z_LJ(T).

The capped model is a copy of the model file of the physical run (results_physical/simulate/GRI-Mech_3.0.yaml). In
the copy, the first of the two duplicate entries of the reaction gets the rate k = min(k1 + k2, Z_LJ) (capped_rate.py)
and the second entry gets k = 0. Every other entry, the thermochemistry and the simulation of each measurement are
those of the run (minimal/simulate.py). Both models run on this computer, so the comparison does not mix two
computers. The script also compares the published model with the misses that the run stored, as a check of the setup.

The script writes capped_check.npz in this folder:
    miss_published_rate, miss_capped_rate   (points x measurements) ln tau_sim - ln tau_meas; the last point is the
                                            published point of GRI-Mech 3.0, the other points are the verified points
    miss_stored                             (verified points x measurements) the misses of the run
    u, measurement_rows, temperature_K, pressure_Pa, measurement_file   of the measurements of the group

Run (from k_ranges, in the ratecamp environment):
    K_RANGES_JOB=minimal/jobs/physical_check_local.yaml python -m reports.gri_oh_h2o2_collision_limit.capped_check
The job file must read results_physical/ with the process executor.
"""
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from reports.gri_oh_h2o2_collision_limit import rates

HERE = Path(__file__).resolve().parent
RESULTS = rates.K_RANGES / "results_physical"
MECHANISM, STEM = "GRI-Mech 3.0", "GRI-Mech_3.0"
WORKERS = int(os.environ.get("CAPPED_CHECK_WORKERS", "8"))


CAPPED_MODEL = HERE / f"{STEM}_capped.yaml"


def write_capped_model():
    """Write the capped copy of the model file of the run. The main process writes it one time, before the workers
    start, thus no worker reads a file that another process is writing."""
    document = yaml.safe_load((RESULTS / "simulate" / f"{STEM}.yaml").read_text())
    entries = [i for i, r in enumerate(document["reactions"]) if r["equation"] == rates.EQUATION]
    if len(entries) != 2:
        raise ValueError(f"expected two duplicate entries of {rates.EQUATION}, found {len(entries)}")
    terms = [[float(document["reactions"][i]["rate-constant"][key]) for key in ("A", "b", "Ea")] for i in entries]
    sigma, epsilon, mu = rates.lennard_jones()
    common = {"equation": rates.EQUATION, "type": "capped-collision", "duplicate": True,
              "sigma_angstrom": sigma, "epsilon_k": epsilon, "reduced_mass": mu}
    document["reactions"][entries[0]] = {**common, "mode": "total", "terms": terms}
    document["reactions"][entries[1]] = {**common, "mode": "zero"}
    document["extensions"].append({"type": "python", "name": "reports.gri_oh_h2o2_collision_limit.capped_rate"})
    CAPPED_MODEL.write_text(yaml.safe_dump(document, sort_keys=False, default_flow_style=None, width=120))


def capped_entries():
    """Return the indices of the two entries of the reaction in the capped model file."""
    document = yaml.safe_load(CAPPED_MODEL.read_text())
    return [i for i, r in enumerate(document["reactions"]) if r["equation"] == rates.EQUATION]


_models = {}


def model(capped):
    """Return the mechanism of this process (minimal.simulate.Mechanism), with the published or the capped rate."""
    if capped not in _models:
        import cantera as ct
        from minimal import parameter_space as space
        from minimal import simulate
        mechanism = simulate.Mechanism(MECHANISM, pd.read_csv(space.OUT / "parameters.csv"))
        if capped:
            mechanism.gas = ct.Solution(str(CAPPED_MODEL))
            for i in capped_entries():                  # set_point must not write the Arrhenius form back into these entries
                mechanism.originals.pop(i, None)
        _models[capped] = mechanism
    return _models[capped]


def simulate_rows(capped, point, rows):
    """Return (row, ln tau) of each measurement of rows at a point."""
    mechanism = model(capped)
    mechanism.set_point(point)
    return [(index, np.log(mechanism.ignition_delay(measurement)[0])) for index, measurement in rows.iterrows()]


def ln_delays(pool, capped, points, measurements):
    """Return ln tau (points x measurements)."""
    chunks = np.array_split(measurements.index.to_numpy(), WORKERS)
    tasks = [(k, measurements.loc[chunk]) for k in range(len(points)) for chunk in chunks]
    result = np.full((len(points), len(measurements)), np.nan)
    position = {row: j for j, row in enumerate(measurements.index)}
    for (k, _), part in zip(tasks, pool.map(simulate_rows, [capped] * len(tasks), [points[k] for k, _ in tasks],
                                            [rows for _, rows in tasks])):
        for row, value in part:
            result[k, position[row]] = value
    return result


def main():
    from minimal import core, fit_test
    from minimal import parameter_space as space
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    group = np.load(RESULTS / "minimal" / f"{STEM}_group.npz")
    verified = np.load(RESULTS / "minimal" / f"{STEM}_verified_points.npz")
    rows, members = group["parameter_rows"], np.where(group["group"])[0]
    chosen = measurements.loc[members]
    ln_measured = np.log(chosen.delay_s.to_numpy())
    points = [fit_test.point_of(parameters, MECHANISM, rows, p) for p in verified["point"]]
    points.append(fit_test.point_of(parameters, MECHANISM, rows, parameters.loc[rows, MECHANISM].to_numpy()))
    write_capped_model()
    start = time.time()
    with ProcessPoolExecutor(max_workers=WORKERS) as pool:
        published_rate = ln_delays(pool, False, points, chosen) - ln_measured
        capped_rate = ln_delays(pool, True, points, chosen) - ln_measured
    np.savez(HERE / "capped_check.npz", miss_published_rate=published_rate, miss_capped_rate=capped_rate,
             miss_stored=verified["miss"], u=chosen.uncertainty_2sigma.to_numpy(), measurement_rows=members,
             temperature_K=chosen.temperature_K.to_numpy(), pressure_Pa=chosen.pressure_Pa.to_numpy(),
             measurement_file=chosen.file.to_numpy().astype(str))
    print(f"{len(points)} points x {len(members)} measurements, two models: {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
