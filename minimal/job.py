"""The job: the study (the system, the mechanisms and the experiments) and the settings of each step.

A job file (YAML) gives the job. minimal/jobs/hydrogen.yaml has every key with its value for the hydrogen study, and
minimal/README.md ("The keys of a job file") gives the meaning of each key and its possible values. The sections:
  run            the steps, the mechanisms of steps 1 and 5 to 10, the folder of the results, and the pool of
                 simulation processes (on one node, or over the nodes of an MPI job)
  system         the name, the folder of the ChemKED files, the bath gases and the ATcT ID of each species (step 3)
  mechanisms     each mechanism of the study, with its Prometheus ID and, when there is one, a local Cantera file
  experiments    the pairs (experiment type, apparatus kind) that step 1 keeps
  measurements   step 1: the ranges of temperature and pressure, the uncertainty and the points to leave out
  parameters     step 4: the anchors and the rules of the allowed ranges
  simulation     step 5 and every later simulation: the time steps and the end of a run
  sensitivities  step 7: the steps of the central differences, the limit for an active parameter, and whether all
                 anchors of a rate become active when one anchor is above the limit
  group          step 8.1: the subsets of parameters and measurements, and the trust square
  walk           step 8.2: the trust square, the stop and the curvature margin
  proven_range   step 10: the region and the samples
  priors         the physical laws and the expert rules on the rate constants (minimal/priors.py), and the switch
The sections system, mechanisms and experiments belong to one study, thus every job file must give them. The other
sections have defaults (DEFAULTS), and a job file gives only the values that it changes. A job file can also start
from another job file with the key base (given_in), for example base: hydrogen.yaml, and give only its changes. A
key that is not known stops the job, thus a misspelt key does not silently give its default.

run.py puts the path of the job file in the environment variable K_RANGES_JOB before it imports the steps. The
simulation processes are new Python processes that inherit this variable, thus they read the same job. Without the
variable (for example, in checks/ and standard/), the job is DEFAULT_JOB, the hydrogen study.
"""
import copy
import os
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parents[1]                  # the folder k_ranges
DEFAULT_JOB = HERE / "minimal" / "jobs" / "hydrogen.yaml"
VARIABLE = "K_RANGES_JOB"

# The pairs (experiment type, apparatus kind) that steps 1 and 5 can read and simulate. Step 1 reads the delay and its
# uncertainty of an ignition delay. Step 5 simulates a constant-volume reactor with the pressure rise of the file. A
# rapid compression machine needs the volume history of each file, and the other experiment types need other reactor
# models. Thus these pairs are possible in ChemKED (PYKED_SCHEMA) but not in this code yet.
SIMULATED = {("ignition delay", "shock tube")}

# process: a pool of processes on the node of run.py. mpi: the MPIPoolExecutor of mpi4py over the ranks of an MPI
# job, on one or more nodes (fit_test.simulation_pool).
EXECUTORS = ("process", "mpi")
STUDY_SECTIONS = ("system", "mechanisms", "experiments")
DEFAULTS = {
    "run": {"from_step": "1", "to_step": "10", "selected_mechanisms": "all", "results": "results", "out": "minimal",
            "executor": "process", "workers": "auto"},
    "measurements": {"temperature_K": [None, None], "pressure_atm": [None, None], "uncertainty_sigmas": 2.0,
                     "low_temperature_limit_K": 1000.0, "left_out": []},
    "parameters": {"anchor_count": 3, "allowed_factor": 2.0, "fcent_margin": 0.2, "fcent_limits": [0.05, 1.0],
                   "rate_network": False, "rate_network_file": "data/rate_network.yaml",
                   "respecth_folder": "data/respecth", "network_sigmas": 2.0, "collision_cap": False,
                   "base_point": False},
    "simulation": {"row": 0, "steps_per_delay": 500, "end_factor": 100.0, "ignition_fraction": 0.2,
                   "after_ignition": 3.0, "absolute_tolerance": 1e-20, "signal_drop": 0.01},
    "sensitivities": {"step_ln": 0.05, "step_fcent": 0.02, "active_limit": 0.1, "all_anchors": False},
    "group": {"parameter_rows": None, "measurement_rows": None, "first_radius": 0.3,
              "smallest_radius": 0.01, "milp_seconds": 300},
    "walk": {"first_radius": 0.05, "end_tolerance": 1e-3, "curvature_memory": 0.5, "edge_margin": 0.01,
             "most_rounds": 40, "continue_walks": False,
             "seed_from": None},
    "widen": {"widen_allowed": False, "first_step_ln": 0.6931471805599453, "first_step_fcent": 0.1,
              "step_growth": 2.0, "most_ln": 2.302585092994046, "most_widenings": 10},
    "proven_range": {"region_factor": 1.5, "samples_per_term": 3, "held_back_every": 5, "seed": 10},
    "priors": {"use_priors": False, "priors_file": "data/priors.yaml", "exponent": "exact"},
}
SYSTEM_KEYS = {"name", "data", "bath_gases", "atct_ids"}
MECHANISM_KEYS = {"prometheus", "file"}


def pyked_allowed():
    """Return the experiment types and the apparatus kinds that the ChemKED schema of PyKED allows."""
    from pyked.validation import schema          # the schema of PyKED, with its included files
    return schema["experiment-type"]["allowed"], schema["apparatus"]["schema"]["kind"]["allowed"]


def path_of(text):
    """Return a path of the job file: relative to the folder k_ranges, or absolute."""
    path = Path(text).expanduser()
    return path if path.is_absolute() else HERE / path


def checked(given, source):
    """Return the job of the dictionary given (from the file source): the defaults with the values of the file, after
    the checks of the module docstring."""
    def stop(message):
        raise SystemExit(f"{source}: {message}")

    known = set(DEFAULTS) | set(STUDY_SECTIONS)
    if set(given) - known:
        stop(f"unknown sections {', '.join(sorted(set(given) - known))}; the sections are {', '.join(sorted(known))}")
    missing = [s for s in STUDY_SECTIONS if not given.get(s)]
    if missing:
        stop(f"every job file must give the sections {', '.join(STUDY_SECTIONS)}; missing: {', '.join(missing)}")
    job = copy.deepcopy(DEFAULTS)
    for section, values in given.items():
        if section in STUDY_SECTIONS:
            continue
        unknown = set(values or {}) - set(DEFAULTS[section])
        if unknown:
            stop(f"unknown keys {', '.join(sorted(unknown))} in {section}; the keys are "
                 f"{', '.join(DEFAULTS[section])}")
        job[section].update(values or {})
    for key in ("from_step", "to_step"):
        job["run"][key] = str(job["run"][key])               # YAML reads 8.1 as a number and "8.1" as text
    if job["run"]["executor"] not in EXECUTORS:
        stop(f"run.executor is {job['run']['executor']}; it must be one of {', '.join(EXECUTORS)}")

    system = given["system"]
    if set(system) != SYSTEM_KEYS:
        stop(f"system needs exactly the keys {', '.join(sorted(SYSTEM_KEYS))}")
    job["system"] = system

    for name, source_of in given["mechanisms"].items():
        if not isinstance(source_of, dict) or "prometheus" not in source_of or set(source_of) - MECHANISM_KEYS:
            stop(f"mechanism {name}: give {{prometheus: ID}} and, for a local Cantera file, also file: PATH. The "
                 "Prometheus ID gives the species identities that steps 2 and 4 need to compare the mechanisms.")
    job["mechanisms"] = given["mechanisms"]
    selected = job["run"]["selected_mechanisms"]
    job["run"]["selected_mechanisms"] = list(job["mechanisms"]) if selected == "all" else selected
    unknown = set(job["run"]["selected_mechanisms"]) - set(job["mechanisms"])
    if unknown:
        stop(f"selected_mechanisms has {', '.join(sorted(unknown))}, which is not in mechanisms")

    types, kinds = pyked_allowed()
    pairs = [(e.get("type"), e.get("apparatus")) for e in given["experiments"]]
    for kind, apparatus in pairs:
        if kind not in types or apparatus not in kinds:
            stop(f"experiment ({kind}, {apparatus}) is not in the ChemKED schema; the types are {', '.join(types)}, "
                 f"and the apparatus kinds are {', '.join(kinds)}")
        if (kind, apparatus) not in SIMULATED:
            stop(f"experiment ({kind}, {apparatus}) is in ChemKED, but steps 1 and 5 cannot read and simulate it yet; "
                 f"they can do {', '.join(f'({k}, {a})' for k, a in sorted(SIMULATED))}")
    job["experiments"] = pairs
    return job


def given_in(path):
    """Return the dictionary of a job file. When the file has the key base (a job file, relative to the folder of
    this file), the result is the dictionary of base with the sections of this file: a study section replaces the
    section of base, and a settings section changes only the keys that it gives."""
    given = yaml.safe_load(Path(path).read_text()) or {}
    base = given.pop("base", None)
    if base is None:
        return given
    merged = given_in(Path(path).parent / base)
    for section, values in given.items():
        if section in STUDY_SECTIONS or not isinstance(values, dict):
            merged[section] = values
        else:
            merged[section] = {**(merged.get(section) or {}), **values}
    return merged


def load(path):
    """Return the checked job of a job file."""
    return checked(given_in(path), path)


FILE = Path(os.environ.get(VARIABLE) or DEFAULT_JOB)
JOB = load(FILE)
RESULTS = path_of(JOB["run"]["results"])
OUT = RESULTS / JOB["run"]["out"]


def setting(section, key):
    """Return one setting of the job."""
    return JOB[section][key]
