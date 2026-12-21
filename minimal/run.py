"""Run a job of the minimal code: the drivers of main.py for the steps from run.from_step to run.to_step.

A job file (YAML) gives the job: the study (the system, the mechanisms and the experiments) and the settings of each
step. minimal/jobs/hydrogen.yaml has every key, and minimal/README.md gives the meaning of each key and its possible
values. job.py reads and checks the job file. A job file can start from another job file with the key base, and then
give only the values that it changes (for example minimal/jobs/hand_example.yaml).

The steps, in their order: 1, 2, 3, 4, 5, 6, 7, 8.1 (the group), 8.2 (the walk to the corners), 9, 9.2 (the
allowed ranges widened; it does nothing unless widen.widen_allowed is true), 10. Step 8 means
8.1 and 8.2. Each step reads the files of the steps before it, thus a job can start at any step when these files
exist. For example, from_step 8 uses the files of steps 1 to 7 and does not make them again. A step starts only when
the step before it ended without an error. Steps 2, 3 and 4 always do every mechanism of the study, because the
parameter table of step 4 has one column for each mechanism. The other steps do run.selected_mechanisms.

Before the first step, the job prints the whole job (the values of the file and the defaults) and writes it to
<results>/jobs/<start time>.yaml, and to <results>/<out>/job.yaml when the job runs a step from 8.1 to 10. Thus the
folders of the results record the jobs that made them.

usage (from k_ranges):  python -m minimal.run JOB_FILE
  example:              python -m minimal.run minimal/jobs/hydrogen.yaml
Slurm, one node:        sbatch minimal/run_minimal.slurm JOB_FILE
Slurm, several nodes:   sbatch minimal/run_minimal_mpi.slurm JOB_FILE   (with run.executor: mpi in the job file)
"""
import argparse
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import yaml

ORDER = ["1", "2", "3", "4", "5", "6", "7", "8.1", "8.2", "9", "9.2", "10"]
TITLES = {"1": "step 1: the measurements", "2": "step 2: the cores of the mechanisms",
          "3": "step 3: the ATcT enthalpies", "4": "step 4: the parameter space",
          "5": "step 5: one simulation", "6": "step 6: the fit test at the published point",
          "7": "step 7: the sensitivities", "8.1": "step 8, part 1: the group",
          "8.2": "step 8, part 2: the walk to the corners", "9": "step 9: the verified range",
          "9.2": "step 9.2: the allowed ranges widened until the data define the ends",
          "10": "step 10: the proven range"}


def steps_between(first, last):
    """Return the steps from first to last in their order. Step 8 is 8.1 as the first step and 8.2 as the last."""
    first, last = ("8.1" if first == "8" else first), ("8.2" if last == "8" else last)
    for step in (first, last):
        if step not in ORDER:
            raise SystemExit(f"unknown step {step}; the steps are {', '.join(ORDER)} (8 means 8.1 and 8.2)")
    if ORDER.index(first) > ORDER.index(last):
        raise SystemExit(f"from_step {first} comes after to_step {last}")
    return ORDER[ORDER.index(first):ORDER.index(last) + 1]


def step_call(step, job, main, measurements):
    """Return the driver of a step and its arguments, from the job."""
    names, setting = job.setting("run", "selected_mechanisms"), job.setting
    return {"1": (main.read_measurements, measurements.DATA, job.RESULTS),
            "2": (main.cut_mechanisms,),
            "3": (main.put_atct_enthalpies,),
            "4": (main.write_parameter_space,),
            "5": (lambda row: [main.simulate_one_measurement(name, row) for name in names],
                  setting("simulation", "row")),
            "6": (main.test_published_fit, names),
            "7": (main.screen_sensitivities, names),
            "8.1": (main.find_largest_group, names, setting("sensitivities", "active_limit"), job.OUT,
                    setting("group", "parameter_rows"), setting("group", "measurement_rows")),
            "8.2": (main.walk_to_all_corners, names, job.OUT),
            "9": (main.write_verified_ranges, names, job.OUT),
            "9.2": (main.widen_allowed_ranges, names, job.OUT),
            "10": (main.write_proven_ranges, names, job.OUT)}[step]


def run(job_file):
    # The steps read the job when Python imports them, and the simulation processes inherit the environment. Thus
    # the variable comes first, and the steps are imported after it. The ranks of an MPI job start before this
    # function, thus run_minimal_mpi.slurm sets the variable before srun, and it must name this job file.
    given = os.environ.get("K_RANGES_JOB")
    if given and Path(given).resolve() != Path(job_file).resolve():
        raise SystemExit(f"K_RANGES_JOB is {given}, but the job file is {job_file}: the simulation processes would "
                         "read another job")
    os.environ["K_RANGES_JOB"] = str(Path(job_file).resolve())
    from minimal import job                      # job.py imports no step, thus it can check the pool first

    if job.setting("run", "executor") == "mpi" and not given:
        raise SystemExit("run.executor is mpi: set K_RANGES_JOB to the job file before srun, thus every rank reads "
                         "the same job (minimal/run_minimal_mpi.slurm does this)")
    if job.setting("run", "executor") == "process" and "mpi4py.futures" in sys.modules:
        raise SystemExit("the job started under mpi4py.futures, but run.executor is process: the other ranks would "
                         "do nothing. Set run.executor to mpi in the job file.")
    from minimal import fit_test, main, measurements

    steps = steps_between(job.setting("run", "from_step"), job.setting("run", "to_step"))
    began_utc = datetime.now(timezone.utc)
    record = yaml.safe_dump({"job_file": str(job.FILE), "started_utc": f"{began_utc:%Y-%m-%d %H:%M:%S}",
                             "executor": job.setting("run", "executor"), "simulation_workers": fit_test.WORKERS,
                             "steps": steps,
                             **{key: (list(map(list, value)) if key == "experiments" else value)
                                for key, value in job.JOB.items()}},
                            sort_keys=False, allow_unicode=True)
    (job.RESULTS / "jobs").mkdir(parents=True, exist_ok=True)
    (job.RESULTS / "jobs" / f"{began_utc:%Y-%m-%dT%H-%M-%S}.yaml").write_text(record)
    if ORDER.index(steps[-1]) >= ORDER.index("8.1"):
        job.OUT.mkdir(parents=True, exist_ok=True)
        (job.OUT / "job.yaml").write_text(record)
    print(f"job {job.FILE}:\n{record}", flush=True)
    try:
        for step in steps:
            driver, *driver_arguments = step_call(step, job, main, measurements)
            print(f"=== {TITLES[step]} ({datetime.now(timezone.utc):%H:%M:%S} UTC)", flush=True)
            began = time.perf_counter()
            driver(*driver_arguments)
            print(f"=== {TITLES[step]}: ended in {time.perf_counter() - began:.0f} s", flush=True)
    finally:
        fit_test.close_pool()                    # the MPI pool, when there is one
    print(f"=== done ({datetime.now(timezone.utc):%Y-%m-%d %H:%M:%S} UTC)", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run a job of the minimal code of k_ranges (steps 1 to 10).",
                                     epilog="minimal/jobs/hydrogen.yaml gives every key of a job file.")
    parser.add_argument("job_file", help="the job file (YAML), for example minimal/jobs/hydrogen.yaml")
    run(parser.parse_args().job_file)
