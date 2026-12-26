"""Step 6 simulates all measurements at one point of the parameters in one mechanism and gives the miss of each delay.

The miss of a measurement is ln(simulated delay / measured delay). 
The measurement uncertainty of a point is uncertainty_2sigma = ln(1 + 2 sigma), with sigma given by the relative standard deviation of its delay in its data file.

The miss in uncertainties is miss / uncertainty_2sigma, and a measurement fits when |miss| <= uncertainty_2sigma. 

The later steps use ln_delays (ln tau of all measurements at several points), point_of (a full point from the
values of some parameters), fits and excess (the fit test and the total excess, from misses).
Run simulate.py first. This step writes results/fit_test/<mechanism>.csv, one row per measurement.
run (from k_ranges): python -m minimal.run JOB_FILE, with from_step: 6 and to_step: 6 in the job file
"""
import contextlib
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from minimal import core
from minimal import parameter_space as space
from minimal import simulate
from minimal import job

OUT = core.RESULTS / "fit_test"


def worker_count():
    """Return the number of simulation processes. os.cpu_count() counts every core of the computer, also the cores
    that Slurm did not give to the job. Thus the count starts from the cores that this process can use
    (os.sched_getaffinity, Linux only; os.cpu_count() on macOS). In a Slurm job, the count is also at most
    SLURM_CPUS_PER_TASK, and every core of the job runs a simulation. Outside Slurm, 2 cores stay free for the
    computer."""
    usable = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 2)
    slurm_cores = os.environ.get("SLURM_CPUS_PER_TASK")
    if slurm_cores:
        return max(1, min(usable, int(slurm_cores)))
    return max(1, usable - 2)


def mpi_worker_count():
    """Return the number of MPI worker processes: every rank of the job but rank 0, which runs run.py. The job must
    start with python -m mpi4py.futures (run_minimal_mpi.slurm), else the ranks are not workers."""
    try:
        from mpi4py import MPI
    except ImportError:
        raise SystemExit("run.executor is mpi, but this Python environment has no mpi4py (minimal/README.md, more "
                         "than one node)")
    ranks = MPI.COMM_WORLD.Get_size()
    if ranks < 2:
        raise SystemExit("run.executor is mpi, but the job has only one MPI rank. Start it with "
                         "srun python -m mpi4py.futures -m minimal.run JOB_FILE (minimal/run_minimal_mpi.slurm).")
    return ranks - 1


EXECUTOR = job.setting("run", "executor")
if EXECUTOR == "mpi":
    WORKERS = mpi_worker_count()
else:
    WORKERS = worker_count() if job.setting("run", "workers") == "auto" else int(job.setting("run", "workers"))

_mpi_pool = None                                   # the MPI pool of the job, made one time (simulation_pool)


def simulation_pool(workers=None):
    """Return the pool of simulation processes, for a with statement.
    run.executor process: a ProcessPoolExecutor with workers (default WORKERS) processes on this node. The with
    statement ends the processes.
    run.executor mpi: the MPIPoolExecutor of mpi4py over every other rank of the job, on every node of the job. It is
    made one time and used by every step. The with statement does not end it; close_pool() ends it at the end of
    the job. MPIPoolExecutor.map has the same arguments as ProcessPoolExecutor.map."""
    global _mpi_pool
    if EXECUTOR != "mpi":
        return ProcessPoolExecutor(max_workers=workers or WORKERS)
    if _mpi_pool is None:
        from mpi4py.futures import MPIPoolExecutor
        _mpi_pool = MPIPoolExecutor()
    return contextlib.nullcontext(_mpi_pool)


def close_pool():
    """End the MPI pool of the job, when there is one."""
    global _mpi_pool
    if _mpi_pool is not None:
        _mpi_pool.shutdown()
        _mpi_pool = None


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
    at a point of the parameters (None: the base values, parameter_space.base_values) in one mechanism."""
    if point is None:
        point = space.base_values(pd.read_csv(space.OUT / "parameters.csv"), name)
    chunks = np.array_split(measurements.index.to_numpy(), workers)
    with simulation_pool(workers) as pool:
        parts = pool.map(simulate_rows, [name] * workers, [point] * workers,
                         [measurements.loc[chunk] for chunk in chunks])
        results = pd.DataFrame([r for part in parts for r in part]).set_index("row")
    table = measurements.join(results)
    table["miss"] = np.log(table.simulated_s / table.delay_s)
    table["miss_in_uncertainties"] = table.miss / table.uncertainty_2sigma
    table["fits"] = table.miss_in_uncertainties.abs() <= 1
    return table


def ln_delays(pool, name, points, measurements):
    """Simulate every measurement at each point (a list of Series) and return ln tau (points x measurements)."""
    chunks = np.array_split(measurements.index.to_numpy(), WORKERS)
    tasks = [(k, measurements.loc[chunk]) for k in range(len(points)) for chunk in chunks]
    result = np.full((len(points), len(measurements)), np.nan)
    position = {row: j for j, row in enumerate(measurements.index)}
    for (k, _), part in zip(tasks, pool.map(simulate_rows, [name] * len(tasks),
                                            [points[k] for k, _ in tasks], [rows for _, rows in tasks])):
        for r in part:
            result[k, position[r["row"]]] = np.log(r["simulated_s"])
    return result


def point_of(parameters, name, rows, values):
    """Return the full point of a mechanism: its base values (parameter_space.base_values), with the parameters
    `rows` at `values`."""
    point = space.base_values(parameters, name)
    point[rows] = values
    return point


def fits(misses, u):
    """Return a flag for each measurement: True when it fits its measurement uncertainty, |miss| <= u. A failed
    simulation (nan) does not fit."""
    with np.errstate(invalid="ignore"):
        return np.abs(misses) <= u


def excess(misses, u):
    """Return the total excess sum max(0, |miss_i| / u_i - 1) over the simulated measurements."""
    with np.errstate(invalid="ignore"):
        return float(np.nansum(np.maximum(0.0, np.abs(misses) / u - 1.0)))
