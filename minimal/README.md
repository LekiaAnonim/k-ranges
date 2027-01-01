# The minimal code of steps 8, 9 and 10

## Why this folder exists

The full code of steps 8 to 10 (the folder `standard`: `start_point.py`, `common_group.py`, `surrogate.py`,
`verified_ranges.py`, `proven_ranges.py`) has many additions. Each addition solves a problem that a test showed. This
folder has the minimal code: the smallest code that does each step. It shows the idea of each step without the
additions. The limitations below show, with numbers, why each addition is necessary and where it goes.

This folder also has steps 1 to 7, thus it does not use code outside it.

## The idea in one paragraph

A point p is a vector of the active parameters. Measurement i fits at p when |miss_i(p)| <= u_i. No point fits all
measurements. Step 8 finds the largest group of measurements that fit together. The feasible set F is the set of
points of the allowed box where every measurement of the group fits.

Step 8 then walks from a point of F to the corners of F. Each parameter has two corners: a point of F with its lowest
value and a point of F with its highest value. Step 9 gives the verified range of each parameter
from these points. Step 10 gives the proven range: a bound that no point of F in a region can pass. Thus
verified range <= true range <= proven range, when the conditions of step 10 hold.

## The chain

| Step | File | It finds | It reads | It writes |
|---|---|---|---|---|
| 8, part 1 | `largest_group.py` | the group (a maximum feasible subsystem) and the start point | the published point | `<mechanism>_group.npz` |
| 8, part 2 | `walk_to_corners.py` | the 2n corners of F, each by a walk with linear programs and direct simulation | the group and the start point | `<mechanism>_corners.npz`; `<mechanism>_walks/` with every direct simulation of the walks |
| 9 | `verified_range.py` | the verified range: the lowest and the highest value of each parameter over the start point and the corners, each checked again by direct simulation; each end is marked when it is at the allowed limit of its parameter (`at_allowed_limit`), and the other parameters at their allowed limit at the point of each end are listed (`others_at_limit_low_end`, `others_at_limit_high_end`) | the start point and the corners | `<mechanism>_verified.csv` |
| 9.2 | `widen_allowed.py` | when `widen.widen_allowed` is true: the allowed limits that hold an end of a verified range move outward (ln 2, then twice the step before while the end follows the limit, up to a cap of ln 10 beyond step 4; F_cent 0.1 up to `fcent_limits`); the walks continue and step 9 runs again, until the data define the ends or the limits reach their caps; limits from the rate network stay | the verified ranges, the walk files | `<mechanism>_allowed.csv`, `_widenings.csv` |
| 10 | `proven_range.py` | the proven range: one quadratic for each measurement in a box about the verified ranges, and the Shor relaxation | the verified ranges | `<mechanism>_proven.csv` |

`problem.py` has the parts that steps 8 to 10 use: the mechanism, direct simulation, the fit test and the slopes.
`checks/check_minimal_on_grid.py` compares each step with the hand-worked example, where a grid of 21 x 21 direct
simulations gives the true answer.

## The files

| File | What it has |
|---|---|
| `measurements.py`, `core.py`, `thermo.py`, `parameter_space.py`, `simulate.py`, `fit_test.py`, `sensitivities.py` | steps 1 to 7 |
| `mechanisms.py`, `falloff_rate.py`, `nagy2015.py` | the mechanism files, the Troe rate of Cantera in Python, and Table 2 of Nagy et al. 2015 (step 4) |
| `problem.py`, `largest_group.py`, `walk_to_corners.py`, `verified_range.py`, `widen_allowed.py`, `proven_range.py` | steps 8, 9, 9.2 and 10 |
| `priors.py` | the physical laws and the expert rules of `data/priors.yaml` as linear constraints on the active parameters |
| `direction_walk.py` | a walk that makes one linear function of the parameters (for example an apparent activation energy) as large as possible, and the measurements and priors that hold its end |
| `main.py` | one driver for each step: it reads the files, calls the step module and writes the files |
| `run.py` | it reads a job file and runs the drivers from `from_step` to `to_step` |
| `jobs/` | example job files |
| `run_minimal.slurm` | it submits `run.py` with one job file to Slurm, on one node |
| `run_minimal_mpi.slurm` | it submits `run.py` with one job file to Slurm, over more than one node (MPI) |
| `run_continue_walk_mpi.slurm`, `run_widen_mpi.slurm` | the cluster jobs that continue the walks to 100 rounds, and that widen the allowed ranges (step 9.2), for one mechanism |
| `submit_physical_laws.sh`, `run_physical_laws_prepare.slurm`, `run_physical_laws_mpi.slurm` | the physical run with the laws: step 4 once, then steps 6 to 9 for each mechanism, each job on its own partition. 15 minutes before its time limit, a mechanism job submits a job that continues the run from step 8.2 (`jobs/physical_laws_<mechanism>_resume_mpi.yaml`) when this job ends. The complete walk files are kept; the walk in progress runs again |
| `figures/` | the figures of the limitations, their captions, and a deck that shows them (see Limitations) |

The step modules have the computation only. The steps are 1, 2, 3, 4, 5, 6, 7, 8.1 (the group), 8.2 (the walk), 9,
9.2 (the widened allowed ranges; it does nothing unless `widen.widen_allowed` is true) and 10. Step 8 means 8.1 and 8.2. Each step reads the files of the steps before it. Thus a run can start at a step
when these files exist, and it does not make them again.

## How to run

A job file (YAML) defines each job. It has two parts:
- The study: the system (the folder of the ChemKED files, the bath gases and the ATcT IDs), the mechanisms (their
  Prometheus IDs) and the experiments (pairs of experiment type and apparatus kind). Every job file gives the study.
- The settings of each step: the steps to run, the folder of the results, and the method values of steps 1 to 10.
  These have defaults in `job.py`.

`jobs/hydrogen.yaml` has every key, with its value for the hydrogen study. The section "The keys of a job file" tells
what each key does and gives the values that are possible. For a new study, copy `jobs/hydrogen.yaml`, change the
sections `system`, `mechanisms` and `experiments`, and give the study its own `results` folder.

A job file can start from another job file with `base:` and give only its
changes (`jobs/hand_example.yaml`). A key that is not known stops the job. An experiment that steps 1 and 5 cannot
read and simulate yet also stops the job. Now they can do only ignition delays in a shock tube. Step 1 writes
`available_experiments.csv`: the files and data points of each experiment in the folder of the data.

Before the first step, the job writes every value that it uses to `<results>/jobs/<start time>.yaml`, and to
`<results>/<out>/job.yaml` when it runs steps 8 to 10. Thus the folders of the results record the jobs that made them.
For a new study, give the job its own `results` folder, because steps 1 to 7 write files with fixed names.

Run from `k_ranges`, with the Python environment active. A step starts only when the step before it ended without an
error.

```
python -m minimal.run minimal/jobs/hydrogen.yaml             # steps 1 to 10, every mechanism
python -m minimal.run minimal/jobs/gri_from_step_8.yaml      # steps 8 to 10, GRI-Mech 3.0, active limit 5
sbatch minimal/run_minimal.slurm minimal/jobs/hydrogen.yaml
```

For a new job, copy a job file and change its values. For example, `from_step: 9` and `to_step: 9` run step 9 only.
`run_minimal.slurm` gives the job file to `run.py`. Its head gives the Slurm settings (32 cores, 64 GB, 2 days).
Add the partition of your cluster there. The job runs one simulation process on each core of the job.

**More than one node.** A pool of processes (`executor: process`) uses only the node of `run.py`, thus a job with more
nodes leaves the other nodes without work. With `executor: mpi`, the pool is the `MPIPoolExecutor` of `mpi4py`, and
each rank of the MPI job on each node is a simulation process. `run_minimal_mpi.slurm` starts the job:

```
sbatch minimal/run_minimal_mpi.slurm minimal/jobs/hydrogen_mpi.yaml
```

The batch script loads Explorer's `OpenMPI/4.1.6` module inside the job and checks that Python can load MPI
before starting the worker ranks. It uses `mpirun`, which reads the nodes and task counts from the Slurm
allocation, avoiding the direct `srun` PMI/PMIx startup failure seen with this configuration. `MPI_LAUNCH`
can override the launcher. Change the module name in the script when using another cluster.

The environment needs `mpi4py`, built with the MPI of the cluster (the head of the script gives an example). Every
node must have access to the same Python environment. The script resolves `PYTHON` (default: `python`) to an
absolute executable path and exports the batch environment to the Slurm steps. To select an environment
explicitly, submit with `PYTHON=/path/to/env/bin/python sbatch minimal/run_minimal_mpi.slurm minimal/jobs/hydrogen_mpi.yaml`.
Every rank reads the job file when it starts, thus the script sets `K_RANGES_JOB` before launching MPI. `run.py` stops when this
variable names another job file, and when a job under `mpi4py.futures` has `executor: process`. The nodes
share only the simulations. The mixed-integer programs of step 8.1 and the relaxation of step 10 run on
the node of rank 0.

The jobs in `jobs/`:

| Job file | Job |
|---|---|
| `hydrogen.yaml` | steps 1 to 10 for every mechanism of the hydrogen study |
| `gri_from_step_8.yaml` | the laptop test: steps 8 to 10 for GRI-Mech 3.0, with an active limit of 5 (10 active parameters) |
| `hand_example.yaml` | the hand-worked example: steps 8 to 10, parameters 25 and 35, measurements 262, 542 and 214 |
| `hydrogen_mpi.yaml` | `hydrogen.yaml` over more than one node (`executor: mpi`), for `run_minimal_mpi.slurm` |

The hand-worked example (two parameters, three measurements):

```
python -m minimal.run minimal/jobs/hand_example.yaml
python -m checks.check_minimal_on_grid compare --out results/minimal_hand
```

The solver HiGHS of `largest_group.py` writes the line "HighsMipSolverData::transformNewIntegerFeasibleSolution
tmpSolver.run();" many times. This line is a message of the solver, not an error.

`python -m checks.check_minimal_on_grid grid-start --out DIR` writes the true group and start point of the grid.
Then a job with `from_step: 8.2` and the same `out` runs the walk and steps 9 and 10 on the true group. Thus a
failure of part 1 of step 8 has no effect on this test.

## The keys of a job file

`job.py` reads and checks the job file. The sections `system`, `mechanisms` and `experiments` give the study. Every job
file must give them, directly or through `base:`. The other sections have defaults (`job.DEFAULTS`), and the values in
`jobs/hydrogen.yaml` are these defaults. Paths are relative to `k_ranges`, or absolute.

**run**

| Key | Meaning | Values |
|---|---|---|
| `from_step`, `to_step` | the first and the last step | 1, 2, 3, 4, 5, 6, 7, 8.1, 8.2, 9, 10; 8 is 8.1 as the first step and 8.2 as the last |
| `selected_mechanisms` | the mechanisms of steps 1 and 5 to 10 | `all`, or a list of names of the section `mechanisms`. Steps 2, 3 and 4 always do every mechanism. |
| `results` | the folder of the results of every step | a path. Steps 1 to 7 write files with fixed names, thus each study needs its own folder. |
| `out` | the folder of steps 8 to 10, in `results` | a name |
| `executor` | the pool of simulation processes | `process`: processes on the node of `run.py`. `mpi`: the ranks of an MPI job, on one or more nodes (below). |
| `workers` | the simulation processes of `process` | `auto` (the cores of the Slurm job; outside Slurm, every core but 2), or a number. With `mpi`, every rank but rank 0 is a simulation process. |

Steps 1 to 7 cost about 187,000 simulations for each mechanism, most of them in step 7.

**system**

| Key | Meaning |
|---|---|
| `name` | the name of the study |
| `data` | the folder of the ChemKED files |
| `bath_gases` | the species of the mixtures that are only diluents |
| `atct_ids` | step 3: the ATcT ID of each formula of the cores (https://atct.anl.gov) |

The ChemKED database (`Prometheus/ChemKED-database`) has 20 other systems: 2-butanol, H2_O2_NOx, Toluene, ammonia,
butanol, ethanol, ethylene, i-butanol, methane, methanol, methanol_NOx, methyl-decanoate, methyl-pentanoate, n-butanol,
n-heptane, n-pentane_NOx, pentane, syngas, syngas_NOx and t-butanol. Step 2 keeps the species that have only the
elements of the other species of the mixtures (for hydrogen: H and O), and the bath gases. Step 3 stops when a
species of a core has no ATcT ID.

**mechanisms**

Each mechanism has its Prometheus kinetic model ID (https://pr.omethe.us), for example `Burke H2: {prometheus: 9}`. A
mechanism can also have a local Cantera file, for example `{prometheus: 41, file: gri30.yaml}`. `gri30.yaml` is the
file that comes with Cantera. Without a file, step 2 downloads the Cantera file of Prometheus one time. Every mechanism
needs its Prometheus ID, because the species identities of Prometheus let steps 2 and 4 find the same reaction in each
mechanism.

**experiments**

A list of pairs `{type: ..., apparatus: ...}`, as ChemKED names them. Step 1 keeps only the files of these pairs.
`job.py` reads the possible values from the ChemKED schema of PyKED:
- experiment types: ignition delay, laminar burning velocity measurement, speciation measurement;
- apparatus kinds: shock tube, rapid compression machine, jet stirred reactor, flow reactor, burner stabilized flame,
  counterflow twin flame, heat flux burner, bunsen burner, outwardly propagating spherical flame.

Steps 1 and 5 can read and simulate only ignition delays in a shock tube (`job.SIMULATED`). Another pair stops the job
before step 1. A rapid compression machine needs the volume history of each file, and the other experiment types need
other reactor models. Step 1 writes `available_experiments.csv`: the files and the data points of each pair in the
folder of the data. For hydrogen, the data has 212 points of ignition delays in a rapid compression machine.

**measurements** (step 1)

| Key | Meaning |
|---|---|
| `temperature_K`, `pressure_atm` | the ranges of the points that step 1 keeps; `null` is no limit |
| `uncertainty_sigmas` | a point fits when its miss is within this number of standard deviations of its delay |
| `low_temperature_limit_K` | below this temperature, step 1 keeps a shock-tube point only when its file gives a pressure rise |
| `left_out` | points with errors in their files: the file, the indices of the points in the file and the reason |

Below about 1000 K, the delay of a shock tube depends on the facility (the pressure rise behind the reflected shock).
Olm et al. 2014 and Varga et al. 2015 and 2016 left out these points for the same reason. Step 1 writes each point that
it leaves out, with its reason, to `left_out_points.csv`.

**parameters** (step 4)

| Key | Meaning |
|---|---|
| `anchor_count` | the anchor temperatures, at equal steps in 1/T over the measured temperatures |
| `allowed_factor` | the allowed range of a rate: from the lowest published value / factor to the highest x factor |
| `fcent_margin`, `fcent_limits` | the allowed range of F_cent: from the lowest published value - margin to the highest + margin, inside the limits |
| `rate_network` | when true, the allowed range of each anchor that direct or theory studies cover comes from the rate network (`minimal/rate_network.py`), widened to contain every published value |
| `rate_network_file` | the input file of the rate network: the rules, the changes to the ReSpecTh studies and the studies that we add by hand |
| `respecth_folder` | the folder of the ReSpecTh files of direct rate constants (k*.xml experiments, t*.xml theory); `data/respecth` has the 80 files on core keys (its README.md) |
| `network_sigmas` | the allowed range of a covered anchor is the network value -+ this number of standard deviations |
| `collision_cap` | when true, the high end of the allowed range of each anchor parameter of a bimolecular rate is at most the collision limit at that anchor, in each bimolecular direction (`priors.collision_caps`, with the laws of `priors.priors_file`). Thus no point of the allowed box breaks the collision limit at an anchor. Default false |
| `base_point` | when true, step 4 also writes the base point of each mechanism (`minimal/base_point.py`, needs `priors.use_priors: true`): the point of the allowed box nearest to the published point at which every row of the priors holds. Steps 6 and 7 simulate there, the parameters that are not active stay at their base values, and the group search starts there. Default false (the published point) |

**simulation** (step 5 and every later simulation)

| Key | Meaning |
|---|---|
| `row` | step 5: the row of `measurements.csv` that step 5 simulates |
| `steps_per_delay` | the largest time step is the measured delay / this number |
| `end_factor`, `ignition_fraction`, `after_ignition`, `signal_drop` | the end of a run (below) |
| `absolute_tolerance` | the absolute tolerance of the solver, on mass fractions |

A run ends at the first of three times:
1. `end_factor` x the measured delay;
2. `after_ignition` x the time of ignition, when the temperature rise reaches `ignition_fraction` of the rise to
   equilibrium at constant volume;
3. `after_ignition` x the time of the highest signal so far, when the signal is then `signal_drop` below it.

OH* has mass fractions near 1e-15. Thus the absolute tolerance is 1e-20, because the default of Cantera made the trace
of OH* noisy.

**sensitivities** (step 7)

| Key | Meaning |
|---|---|
| `step_ln`, `step_fcent` | the steps of the central differences: for ln k and the collider ratios, and for F_cent |
| `active_limit` | a parameter is above the limit when, over its allowed range, it moves a delay by more than this number of uncertainties (linear estimate). Step 8.1 uses the active parameters. |
| `all_anchors` | false (default): the parameters above the limit are active. true: when one anchor of a rate (one reaction and one kind, for example ln k, ln k0(Ar), F_cent or one collider ratio) is above the limit, all anchors of this rate are active, because a fixed anchor holds the shape of ln k(T). The screening file has the column `above_limit` and the column `active`. |

**group** (step 8.1)

| Key | Meaning |
|---|---|
| `parameter_rows` | rows of `parameters.csv` in place of the active parameters of step 7; `null` is the active parameters |
| `measurement_rows` | rows of `measurements.csv` in place of every measurement; `null` is every measurement |
| `first_radius`, `smallest_radius` | the half-width of the first and of the smallest trust square, in units of the parameters |
| `milp_seconds` | the time limit of one mixed-integer linear program |

**walk** (step 8.2)

| Key | Meaning |
|---|---|
| `first_radius` | the half-width of the first trust square, as a fraction of each allowed width |
| `end_tolerance` | the walk stops when a step is smaller than this fraction of the allowed width |
| `curvature_memory` | an earlier curvature counts with this factor in each new round |
| `edge_margin` | the smallest margin of each measurement at the first radius, as a fraction of u; it becomes smaller with the radius |
| `most_rounds` | the largest number of rounds of one walk |
| `continue_walks` | when true, a walk that has its file continues when it stopped at its largest number of rounds and `most_rounds` is larger, or when its corner is short of a known point by more than 2 x `end_tolerance` of the allowed width (`walk_to_corners.continuation`) |
| `seed_from` | the out folder of an earlier run with the same active parameters, or empty. Its start point and corners are tested: a point that is in the allowed box, satisfies the priors and fits the group in direct simulation is a point where a new walk can begin. A new walk begins at the point that is farthest on its side (`walk_to_corners.seed_points`, `begin_of`; the test is kept in `<mechanism>_walks/seeds.npz`) |

**widen** (step 9.2)

| Key | Meaning |
|---|---|
| `widen_allowed` | when true, step 9.2 widens the allowed limits that hold an end of a verified range, and walks again; when false, step 9.2 does nothing |
| `first_step_ln` | the first widening of a side of ln k, ln k0 or a collider ratio (ln 2) |
| `first_step_fcent` | the first widening of a side of F_cent |
| `step_growth` | when the end follows the limit again after a widening, the next step is this number times the step before |
| `most_ln` | the cap: a limit moves at most this much beyond its step-4 value (ln 10); F_cent stays inside `parameters.fcent_limits` |
| `most_widenings` | the largest number of widenings |

With step 9.2, `walk.most_rounds` is the number of new rounds of each walk that continues after a widening.

**proven_range** (step 10)

| Key | Meaning |
|---|---|
| `region_factor` | the region is the verified range made this number of times wider |
| `samples_per_term` | the samples for each term of the quadratic |
| `held_back_every` | one sample in this number is held back to measure the error |
| `seed` | the seed of the random samples |

**priors** (steps 8 to 10; `priors.py`)

| Key | Meaning |
|---|---|
| `use_priors` | true: the physical laws and the expert rules of `priors_file` are linear constraints G p <= h in steps 8.1, 8.2, 9 and 10. The group search and the walks keep each step inside them, a verified point counts only when it satisfies them, and step 10 adds them to the relaxation. false: no priors. |
| `priors_file` | the file of the priors (default `data/priors.yaml`): the test temperatures (a list, `temperatures_K`, or a grid step over the temperature range of the simulations, `temperature_step_K`), the laws (detailed balance A1, the collision limit A2, the floor of the temperature exponent A3 between anchors or local), the Lennard-Jones table and the expert rules. The file explains each key; `data/priors_laws.yaml` has the grid and the local floor. The rows hold at the grid temperatures and at the temperatures that `law_cuts.py` adds: the base point, the start point of the group and the corners of the walks are searched for a break between the grid temperatures (1 K grid and the peak between its temperatures), and each break adds its temperature to `results/parameters/added_law_temperatures/<mechanism>.csv`, after which the step finds its point again. |
| `exponent` | the temperature exponent d ln k / d ln T of the published rates in the rows of the floor of the temperature exponent (law A3). `exact` (the default) calculates it from the Arrhenius terms of the mechanism. `central_difference` uses a central difference of the published ln k with a step of 1e-4 in ln T, as the runs before the exact exponent did; the two differ by about 1e-8, except at a temperature where the thermodynamic polynomials of a species change range. Use `central_difference` only to continue the results of such a run, because its base point and its points are on the floor of these rows. |

`python -m minimal.priors JOB_FILE` prints the rows of each mechanism, the rows that the published values of inactive
parameters fail, and the points of `<mechanism>_verified_points.npz` that fail the priors.

## Results on the hand-worked example

The result files of this section and the next are in `results1/minimal_test`: `hand` (the group from the published
point), `hand_grid_start` (the group of the grid), `gri_from_step_8a`, `gri_own_search` and the log `gri_log.txt`.
These files and the two sections come from the minimal walk before the additions of limitation 3. Limitation 3 gives
the results of the walk with the additions.

The grid gives the true answer at a grid step of 0.080 in ln k0(Ar) and 0.072 in ln k. The full code is
`start_point.py` for the group, `walked_ranges.py` (prototype) for the walk and `proven_ranges.py` for step 10.

**The group (step 8, part 1), from the published point:**

| Mechanism | Largest group on the grid | Group of the minimal code | What happened |
|---|---|---|---|
| Burke H2 | ABC (3 grid points) | BC | In the trust squares of 0.3 and 0.15, the linear model predicted 3 measurements. Direct simulation gave 1. |
| Glarborg 2018 | ABC (2 grid points) | BC | The same as Burke H2. |
| GRI-Mech 3.0 | AB (12 grid points) | C | In each trust square, the linear model predicted 1 measurement, thus no step could fit more. |

**The ranges on the true group (the grid gives the group and the start point):**

| Mechanism | Parameter | Grid points that fit | Minimal verified | Full walk | Minimal proven | Full proven |
|---|---|---|---|---|---|---|
| Burke H2 | ln k0(Ar) | 34.6636 to 34.8229 | 34.6636 to 34.8976 | 34.6636 to 34.9036 | 34.6636 to 34.9528 | 34.6636 to 34.9042 |
| Burke H2 | ln k | 24.1408 to 24.2133 | 24.0842 to 24.2586 | 24.0747 to 24.2607 | 24.0673 to 24.2877 | 24.0737 to 24.2623 |
| Glarborg 2018 | ln k0(Ar) | 34.7433 to 34.8229 | 34.6636 to 34.8628 | 34.6636 to 34.9542 | 34.6636 to 34.9126, high face fails | 34.6636 to 34.9577 |
| Glarborg 2018 | ln k | 24.1408 to 24.2133 | 24.1087 to 24.2495 | 24.0855 to 24.2939 | 24.0815 to 24.2758 | 24.0847 to 24.2974 |
| GRI-Mech 3.0 | ln k0(Ar) | 34.9026 to 35.7788 | 34.8565 to 35.8514 | 34.6938 to 35.8517 | 34.6636 to 36.1001, high face fails | 34.6768 to 35.8536 |
| GRI-Mech 3.0 | ln k | 24.3583 to 25.2282 | 24.3152 to 25.3007 | 24.2050 to 25.3007 | 24.3053 to 25.3007, **false low end** | 24.1938 to 25.3007 |

Only the ranges of Burke H2 are proven by the minimal code. For Glarborg 2018 and GRI-Mech 3.0, one face fails, thus
no range of these mechanisms is proven. Check 4 of `checks/check_minimal_on_grid.py` simulates a line 0.01 past each
proven end:
- Glarborg 2018: 2 points fit past the high end of ln k0(Ar), and 1 point fits past the high end of ln k. These
  points are outside the region (limitation 8).
- GRI-Mech 3.0: 5 points fit past the low end of ln k. These points are inside the region (limitation 7).

The verified ranges contain every grid point that fits (shortfall 0). The grid is too coarse to show how far the walk
stops short.

## Results on the laptop test (GRI-Mech 3.0, 10 active parameters, 650 measurements)

Two chains ran on the laptop:
- Chain B: the group and the start point of the full step 8a (420 of 650 measurements), then the minimal walk, step 9
  and step 10.
- Chain A: the whole minimal code from the published point.

The full walk (`walked_ranges.py`) gives the reference widths. It started from the same group as chain B.

| Result | Chain B | Chain A |
|---|---|---|
| Group | 420 (full step 8a) | 399; after each kept round: 245, 333, 377, 395, 396, 399 |
| Measurements above 0.99 u at the start point | 10 | 11 (largest 1.0000 u) |
| Corners that moved more than END_TOLERANCE x width | 1 of 20 | 0 of 20 |
| Walk: direct simulations and time | 139,440 in 1,382 s | 122,094 in 898 s |
| Verified width / width of the full walk | 0.006 to 0.188 (median 0.040) | 0 for all 10 parameters |
| Step 10: points, time | 198 (39 held back), 568 s | 198 (39 held back), 554 s |
| Step 10: largest epsilon / u | 0.001 | 0.000 |
| Step 10: faces that fail | 20 of 20 | 20 of 20 |
| Proven | no | no |

What the results show:
1. The group search of chain A stops at 399 measurements. The full step 8a finds 420. In two rounds, the linear
   model predicted 401 measurements, and direct simulation gave 394 and 395 (limitation 1).
2. The walk is the first step that fails on GRI-Mech 3.0. At the start point, 10 or 11 measurements are within 1 % of
   their uncertainty. The linear program puts these measurements on the edge, and direct simulation puts some of them
   outside. Thus the walk rejects each step. After 6 rejections, the radius is 0.05 / 64 = 0.00078, which is smaller
   than END_TOLERANCE (limitations 2 and 3). In chain A, 4 walks stop at the first round: a measurement at 1.0000 u
   stops the move in the linear model.
3. Step 9 can only give the points of the walk. The verified widths are 0.0001 to 0.0043 in chain B and 0 in chain A.
4. Step 10 makes the region 1.5 times the verified range. Thus the region is 0.0002 to 0.0065 wide in chain B and has
   no width in chain A. In a region this small, the quadratics are almost exact (largest epsilon 0.001 u), but F
   crosses every face. Thus no range is proven (limitation 8). In chain A, the region is one point. The program still
   writes bounds equal to the verified point, and the flag says "NOT proven".
5. Steps 9 and 10 can only be as good as the walk. The walk used 139,440 direct simulations, but it moved only one
   corner.

## Limitations, their evidence and the additions of the full code

Each limitation has four parts: what happens, the evidence, the addition of the full code, and its place in the
minimal code. The evidence comes from the result files in `results1/minimal_test` and from the result files of the
full code.

Each limitation has a figure in `figures/`. Most figures use the hand-worked example. With two parameters, the
feasible set F is an area on a map, and direct simulation shows this area. `figures/captions.md` gives the caption of
each figure with its numbers.

To make the figures again (from k_ranges):
```
K_RANGES_JOB=minimal/jobs/hand_example.yaml python -m minimal.figures.limitation_data
python -m minimal.figures.limitation_figures
NODE_PATH=<folder with pptxgenjs> node minimal/figures/build_limitations_deck.js
```
The first command makes the direct simulations of the maps and of the group search. It is the slow command. It
writes them to `results1/minimal_test/limitation_figures`. The second command makes the figures, the captions and
`figures/limitation_numbers.json`. The third command makes the deck `figures/minimal_limitations.pptx` from the
figures and the numbers.

### Step 8, part 1: the group

**1. The search stops at a group that is too small.** The search keeps a step only when more measurements fit. Near
an explosion limit, the linear model is wrong: a step that promises more measurements gives fewer in direct
simulation. Then the search keeps no step, and it stops.

![Limitation 1](figures/limitation_1_group.png)

- Evidence: on the hand-worked example, the minimal code finds BC (Burke H2, Glarborg 2018) and C (GRI-Mech 3.0). The
  grid shows ABC and AB. For Burke H2, the linear model predicted 3 measurements and direct simulation gave 1. A
  wrong group makes every later step wrong. For the group BC of Burke H2, the verified range of ln k0(Ar) is 35.0294
  to 35.2161. The grid points where BC fits go from 34.6636 to 34.9823. In the laptop test, the minimal code finds 399
  measurements for GRI-Mech 3.0, and the full step 8a finds 420.
- Addition in the full code: the total excess (`start_point.py`, `largest_group_in_every` and `search`). The program
  also brings the other measurements closer to their uncertainty. The search keeps a step with the same number of
  measurements and a smaller total excess. In the laptop test, Glarborg 2018 kept one such round (418 measurements,
  total excess 294.3 to 293.1).
- Place: the objective of `largest_group_step` and the rule that keeps a step in `search`.

**2. Some measurements of the group are on the edge of their uncertainty at the start point.** The search ends at the
point where the last program put measurements on the edge.

The full code then moves to the point of largest margin. At this point, the measurement of the group that is closest
to its edge is as far inside as possible. One linear program finds the step to this point, inside the trust square.
The program finds the largest t with |miss_i + S_i s| <= u_i (1 - t) for each measurement i of the group. Direct
simulation keeps the move only when the whole group fits there. The code calls this point the middle of the group.

![Limitation 2](figures/limitation_2_edge.png)

- Evidence: in the laptop test of the full code, the move to the point of largest margin (`moved_to_middle`) added 1
  measurement for Burke H2 and 2 for Glarborg 2018 (groups of 413, 420 and 420, against 412, 418 and 420 without the
  move). The three added measurements were 1.000 to 1.002 u at the last point and 0.924 to 0.987 u at the new point.
- Addition in the full code: `start_point.middle_of_group` and `moved_to_middle`.
- Place: in `main.find_largest_group`, after `search` and before `np.savez`.
- Test of the move for the walk (2026-12-04): the walk started at the point of largest margin, after the three additions
  of limitation 3 (stage 4 in the table of limitation 3). For GRI-Mech 3.0, this point had a linear margin of only
  0.009 u, and the largest |miss| / u became 0.992 in place of 0.995. The verified widths did not become better.
  Thus the move is not in the walk. Its effect on the size of the group is not tested in the minimal code.

### Step 8, part 2: the walk to the corners

**3. The walk stops short of the corner.** The linear program puts measurements exactly on the edge of their
uncertainty in the linear model. The linear model is not exact, thus direct simulation puts some of them just
outside. Direct simulation rejects the step, and the radius becomes half as large. After some rejections, the radius
is smaller than END_TOLERANCE and the walk stops.

The first figure shows one step of the walk without additions (stage 0). The step starts at the point where this
walk stopped: GRI-Mech 3.0, group AB, the low corner of ln k0(Ar). Measurement B is on its edge there, and the
program moves along this edge. The linear model with forward-difference slopes gives 1.000 u at the end of the step.

Direct simulation gives 1.026 u, and B is outside after 0.05 of the step. Along the step, direct simulation is
almost a straight line. Thus the error is in the slope, not in the curvature along the step. The error of a forward
difference with a step h is about the curvature of ln tau times h / 2. Here h = 0.05, and this step is large
compared with the steps of the walk.

The linear model with central-difference slopes gives 1.024 u, close to direct simulation. For measurement A, the
forward slope gives -0.92 u at the end of the step, and direct simulation gives -0.36 u. The second figure shows
what each addition changed.

![Limitation 3: one step of stage 0](figures/limitation_3_curvature.png)

![Limitation 3: the stages](figures/limitation_3_walk.png)

- Evidence: on the hand-worked example with the true group, 7 of 12 walks stop for this reason. The verified range is
  shorter than the range of the full walk at 9 of 12 ends. The largest differences are 0.163 and 0.110
  (GRI-Mech 3.0, the low ends of ln k0(Ar) and ln k). The next is 0.091 (Glarborg 2018, the high end of ln k0(Ar)).
  In the laptop test (GRI-Mech 3.0, the group of the full step 8a), 19 of 20 walks do not move. The verified widths
  are 0.006 to 0.188 of the widths of the full walk.
- Addition in the full code (`walked_ranges.py`): a curvature margin, thus the band of each measurement is
  u - curvature x radius^2, and bisection on a rejected step, thus the walk keeps the last point that fits on the
  step. The walk also uses central differences. Its docstring records that forward differences did not work on the
  hand-worked example.
- Added to the minimal code (2026-12-04), one addition at a time: the band in `corner_step`, `last_fitting_point` for
  a rejected step in `walk`, and `problem.central_slopes`. Each stage ran on the hand-worked example (the group
  of the grid) and on the laptop test (GRI-Mech 3.0, the group of step 8a). The reference is the full walk from
  the same group. The shortfall of an end is the distance from the end of the full walk to the minimal end, in the
  direction of the range. A negative shortfall shows that the minimal end is further out. Direct simulation shows
  that the group fits at each minimal end.

  | Stage | Hand: largest shortfall (Burke, Glarborg, GRI) | GRI: walks that moved | GRI: width / full width, median (lowest) | GRI: largest shortfall | GRI: ends short by more than 0.01 | GRI: direct simulations |
  |---|---|---|---|---|---|---|
  | 0: no addition | 0.0095, 0.092, 0.163 | 1 of 20 | 0.040 (0.006) | 0.152 | 14 | 139,440 |
  | 1: margin | 0.0029, 0.063, 0.120 | 2 of 20 | 0.177 (0.014) | 0.129 | 12 | 151,620 |
  | 2: 1 and bisection | 0.0068, 0.058, 0.085 | 20 of 20 | 0.765 (0.447) | 0.048 | 5 | 493,080 |
  | 3: 2 and central differences | 0.0012, 0.0000, 0.0011 | 20 of 20 | 1.006 (0.922) | 0.019 | 1 | 666,960 |
  | 4: 3 and the move to the point of largest margin | 0.0001, 0.0004, 0.053 | 20 of 20 | 1.012 (0.901) | 0.022 | 1 | 623,280 |

  The minimal walk has stages 1 to 3. The margin alone did not move the walks of GRI-Mech 3.0, because the band of a
  measurement on the edge stays at |miss|. Bisection moved all 20 walks. Central differences then gave the widths
  of the full walk. Stage 4 did not make the widths better, and the hand-worked example of GRI-Mech 3.0 became worse
  (limitation 2). The stage 3 walk of GRI-Mech 3.0 took 4,973 s on the laptop.
- Stage 3 stops short in the cluster run (2026-12-10, GRI-Mech 3.0, 17 active parameters, 429 measurements). Each
  of the 34 walks had a rejected step in every round, and stopped after 6 or 8 rounds. The walks went 0.023 to 0.074
  of the allowed width, and each corner had 6 to 14 measurements above 0.99 u. Later, the gate tests found fitting
  points much further out (for example, row 6 to 31.357, where the walk stopped at 30.784).
  - The cause: 4 measurements were at 0.9995 to 1.0000 u at the start point. A step changed them by only 0.0001 to
    0.0017 u in direct simulation, but this put them outside. The band of a measurement on the edge was never smaller
    than |miss|, thus the next step failed again.
- Added (2026-12-13), in `walk_to_corners.py`:
  - a first linear program that moves the measurements outside their band back inside it, before the second program
    moves p_k;
  - an edge margin of EDGE_MARGIN x u x radius / FIRST_RADIUS (job key `edge_margin`, 0.01);
  - p_k never moves away from its corner (without this, one round moved p_k back by 0.074 of the width);
  - the radius becomes two times larger only after a step that moves p_k. After a step that fits and only moves
    measurements inside, it becomes half as large (without this, the radius became 0.4, and p_k moved by only 0.014
    of the width in 8 rounds).
  - Test (`checks/check_walk_back_inside.py`, 12 rounds for each corner, from the start point of the cluster run):

    | Corner | Cluster walk | New walk | Furthest known fitting point | Allowed end | Simulations |
    |---|---|---|---|---|---|
    | row 6, high | 30.784 (0.038 of the width) | 31.537 (0.339) | 31.357 | 31.589 | 170,742 in 1,281 s |
    | row 12, high | 32.256 (0.042) | 32.667 (0.265) | 32.667 | 32.667 | 153,153 in 1,191 s |

    The group fits at both new corners in a new direct simulation (largest |miss| / u 0.997 and 0.990). Both walks
    stopped at 12 rounds. The row 12 walk is at the allowed end. The row 6 walk is 0.021 of the width from it.
- Added (2026-12-13): step 8.2 keeps every direct simulation. The folder `<out>/<mechanism>_walks/` has `start.npz`
  (the misses and the slopes at the start point) and one file for each walk (the points, the misses, the call of
  `problem.misses` for each point, and the corner). A walk that has its file does not run again, thus a job can
  continue after the time limit of the cluster. `problem.recording` keeps the simulations. The cluster job for the
  three mechanisms is `minimal/run_new_walk_mpi.slurm` with the job files `minimal/jobs/new_walk_*_mpi.yaml`.
- Added (2026-12-18): a walk can continue (`continue_walks: true`). In the 40-round cluster run, 15 of 114 walks
  stopped at 40 rounds, and 6 walks stopped at END_TOLERANCE short of a point that another walk found (0.003 to
  0.118 of the allowed width). `walk_to_corners.continuation` selects these 21 walks. Each one begins at the
  farthest known point on its side (the verified end of step 9) and can do `most_rounds` rounds in all.
  `main.continued_walk` writes the walk file again with the simulations of both walks and the earlier corner. The
  cluster job is `minimal/run_continue_walk_mpi.slurm` with the job files `minimal/jobs/continue_walk_*_mpi.yaml`
  (100 rounds).

**4. The walk is expensive.** Each new point of the walk needs the slopes: 2n simulations of the whole group with
central differences.

![Limitation 4](figures/limitation_4_cost.png)

- Evidence: in the laptop test, the full walk needed 519,120 direct simulations and 5,071 s for GRI-Mech 3.0. The
  minimal walk with the additions of limitation 3 needed 666,960 direct simulations and 4,973 s.
- Done (2026-12-10): the walks share the slopes at the start point. All 2n walks start at the same point, and each walk
  calculated the same central slopes there. Now `walk_to_all_corners` calculates them one time and gives them to
  each walk. The corners file gives these simulations as `start_simulations`.
  - Test: the walk ran again from the group files of stage 3, on the hand-worked example and on GRI-Mech 3.0
    (results/minimal_test/shared_start_slopes). The corners, the misses, the rounds and the reasons for the stop are
    the same as in stage 3, with a difference of 0.
  - GRI-Mech 3.0: 507,360 direct simulations in place of 666,960 (24 % fewer), and 4,185 s in place of 4,973 s.
- Addition (prototype, not in the full code): end-targeted active learning (`end_targeted.py`). A Gaussian process of
  each measurement replaces most direct simulations. In the laptop test, it needed 21,000 direct simulations. Its
  median gain over step 9 is 0.96 of the gain of the walk.
- Place: `walk` takes the model in place of direct simulation, and direct simulation checks only the aimed points.

### Step 9: the verified range

**5. Nothing shows how far the true end is beyond the verified end.** Each verified end is a point of F. The minimal
code does not test a point beyond the end.

![Limitation 5](figures/limitation_5_beyond.png)

- Evidence: on the hand-worked example, the grid check gives a shortfall of 0 at all ends, but the full walk reaches
  further at 9 of 12 ends (limitation 3).
- Addition in the full code: the check of step 9 (`checks/check_verified_ranges.py`) simulates a line 0.01 beyond each
  end and counts the points that fit.
- Place: a check 5 in `checks/check_minimal_on_grid.py`.

The full step 9 (`verified_ranges.py`) finds the ends with quadratic surrogates in pieces, and direct simulation sets
each end. In the laptop test, the full walk reached further than this step 9 at 20 of 20 ends. Thus the minimal
chain uses the walk for the verified range, and the surrogates appear only in step 10.

### Step 10: the proven range

**6. One quadratic is not accurate over the whole region.** The region is the box where step 10 works. Its centre is
the middle of the verified ranges. Its half-width is 1.5 times half the verified width, and the allowed limits cut
it. Step 10 samples points in the region and fits one quadratic of each measurement. epsilon is the largest error at
the held-back points.

As in B2BDC, step 10 adds epsilon to the uncertainty: a point fits the surrogate problem when |quadratic| <= u +
epsilon. The region can be wide, and ln tau changes fast near an explosion limit.

![Limitation 6](figures/limitation_6_quadratic.png)

- Evidence: on the hand-worked example with the true group, the largest epsilon / u is 0.649 (Burke H2), 0.326
  (Glarborg 2018) and 10.04 (GRI-Mech 3.0, median 5.68). The proven range of ln k0(Ar) of GRI-Mech 3.0 is 34.6636 to
  36.1001. The full code gives 34.6768 to 35.8536.
- Addition in the full code: the ridge frame (`region.py`) and pieces. The region is a box in the directions of the
  singular value decomposition of S, narrow across the ridge of the data. A piece is cut into halves when its
  held-back error is more than 0.3 u (`verified_ranges.SPLIT_LIMIT`). On the hand-worked example, GRI-Mech 3.0 needs 13
  pieces.
- Place: `region_of` and `fitted_quadratics`.

**7. A bound can be false inside the region.** epsilon is the largest error at the held-back points. The error at
another point can be larger. Then the relaxation removes points that fit.

![Limitation 7](figures/limitation_7_false_bound.png)

- Evidence: for GRI-Mech 3.0, the bound on the low end of ln k is 24.3053. At ln k = 24.205 and
  ln k0(Ar) = 34.6955, inside the region, the group fits in direct simulation. The error of the quadratic of
  measurement A there is 1.61 times its epsilon, and epsilon came from 3 held-back points. Check 4 finds 5 points
  that fit 0.01 past this bound.
- Addition in the full code (`proven_ranges.corrected_bounds`): direct simulation at the point of each bound. Where
  the error is more than epsilon, epsilon becomes 1.2 times this error, and the relaxation finds the bounds again.
  On the hand-worked example, the errors at the bounds were 0.8 to 4.7 times the held-back error. This addition tests
  the error only at the points of the bounds.
- Place: in `main.write_proven_ranges`, after the bounds and before the face test.
- Done (2026-12-10): a first check of the bounds. Each verified end fits in direct simulation, thus a correct proven
  range contains it. A bound can exclude a verified end by more than 1e-6 of the half-width of the region. Then
  step 10 gives NOT proven and names the bound in the column `excludes_verified`. The check needs no simulation. It
  finds a false bound only when the bound excludes a verified end.
  - Before this check, a round-off error hid the false bound of the hand-worked example (grid start, fixed walk). The
    high face of its region was one round-off step inside the allowed limit of ln k, thus the face test ran there and
    failed. Now `proven_range.region_of` finds the faces inside the allowed box before the cut to the box.
  - Test (results1/minimal_test/step10_guard_test): step 10 ran again on the hand-worked example. The bounds are the
    same as before. GRI-Mech 3.0 is NOT proven, because the bound 24.3031 excludes the verified end 24.2038 by
    0.0993. Burke H2 and Glarborg 2018 stay proven.
  - On the cluster run with an active limit of 3, the round-off error added 3 failed faces: 2 for Burke H2 and 1 for
    Glarborg 2018. No bound excludes a verified end. The ranges of the three mechanisms stay NOT proven.

**8. The region is too small, thus a face fails.** The region comes from the verified ranges. When the walk stops
short (limitation 3), the feasible set crosses a face of the region.

![Limitation 8](figures/limitation_8_region.png)

- Evidence: on the hand-worked example, the high face of ln k0(Ar) fails for Glarborg 2018 and GRI-Mech 3.0. For
  Glarborg 2018, check 4 finds 2 points that fit past the high end of ln k0(Ar). It finds 1 point that fits past the
  high end of ln k. These points are outside the region. In the laptop test of the full code, 19 of 20 faces of the
  first region failed. In the laptop test of the minimal code, 20 of 20 faces fail in both chains, because the walk
  did not move (limitation 3).
- Addition in the full code: a piece with failed faces becomes 1.5 times wider at those faces, and step 10 runs
  again (`proven_ranges.enlarged_piece`, at most 10 times).
- Place: a loop about the bounds and the face test in `main.write_proven_ranges`.

**9. A separate part of F is not excluded.** The face test shows that the part of F connected to the start point
stays in the region. It cannot show that no other part of F exists in the allowed box.

![Limitation 9](figures/limitation_9_island.png)

- Evidence: none yet. The full code has the same limitation.
- Addition: step 10b (`island_search.py`), not written yet.

### Other differences, not measured

- The trust square of the group search does not become larger after a kept step. The full code doubles it.
- The relaxation of step 10 has only W_jj <= 1 from the box. The full code also keeps the product of each two linear
  conditions of the piece.
- Step 10 uses only the solver Clarabel. The full code uses SCS when Clarabel fails.

## Next steps

Put one addition at a time into the minimal code. After each addition, run `checks/check_minimal_on_grid.py` and the
laptop test of GRI-Mech 3.0. Write the numbers before and after the addition in this file. The proposed order:
1. Done (2026-12-04): the walk (limitation 3). The curvature margin, bisection on a rejected step and central
   differences are in the minimal walk. The move to the point of largest margin did not make the walk better
   (limitation 2).
2. The group (limitation 1): the total excess. Test: 420 measurements for GRI-Mech 3.0, and ABC and AB on the grid.
3. Step 10 (limitations 6, 7 and 8): the test of epsilon at the bounds, the pieces in the ridge frame and the growth
   of the region. Test: check 4 finds no point that fits past a proven end, and every face passes.
4. The cost (limitation 4): end-targeted active learning in place of most direct simulations of the walk. Add it only
   after item 1 works, so that the test has a correct reference.
5. Check 5 of step 9 (limitation 5) and step 10b (limitation 9).
