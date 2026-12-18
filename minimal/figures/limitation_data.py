"""The direct simulations that the figures of the limitations need, and that no step writes.

The figures of the limitations (limitation_figures.py) use the hand-worked example: two parameters (ln k0(Ar) of
H + O2 + M and ln k of H + O2 <=> O + OH) and three measurements (A, B and C). This script writes two kinds of files
to results1/minimal_test/limitation_figures:
  1. fine_map_<mechanism>.npz: the miss in uncertainties of each measurement at each point of a MAP_POINTS x MAP_POINTS
     grid over the allowed box. Every third point is a point of the 21 x 21 grid of checks/check_minimal_on_grid.py.
     The script compares the two grids at these points and prints the largest difference.
  2. zoom_map_<mechanism>.npz: the same on a ZOOM_POINTS x ZOOM_POINTS grid over a small window (ZOOM_WINDOWS), where F
     is thinner than a step of the fine map.
  3. curvature_step.npz: one step of the walk without additions (stage 0 of limitation 3), from the point where
     that walk stopped (the low corner of ln k0(Ar) of GRI-Mech 3.0, group AB). The step comes from the linear
     program of walk_to_corners.corner_step with no margin and slopes by forward differences, as in stage 0. Direct
     simulation and the linear model give the misses at CURVATURE_POINTS points along the step. The file also has
     the linear model with slopes by central differences (stage 3) at the same point, for comparison.
  4. search_<mechanism>.csv: each round of the search of step 8, part 1, from the published point: the point before the
     round, the trial point, the trust radius, the count that the linear model predicted, the count of direct
     simulation and whether the search kept the step.
run (from k_ranges): K_RANGES_JOB=minimal/jobs/hand_example.yaml python -m minimal.figures.limitation_data
"""
import numpy as np
import pandas as pd

from minimal import core
from minimal import fit_test
from minimal import largest_group as group_search
from minimal import problem as pr
from minimal import walk_to_corners

PARAMETER_ROWS = [25, 35]
MEASUREMENT_ROWS = [262, 542, 214]
MAP_POINTS = 61
ZOOM_POINTS = 41
CURVATURE_POINTS = 21
# the laptop results; the cluster run of 2026-12-10 moved them from results to results1
LAPTOP = core.HERE / "results1"
STAGE_0 = LAPTOP / "minimal_test" / "walk_stages" / "walk_0_none" / "hand"
# (ln k0 low, ln k0 high), (ln k low, ln k high): the low end of the band of GRI-Mech 3.0 (limitations 5 and 7) and
# the high face of the region of Glarborg 2018 (limitation 8)
ZOOM_WINDOWS = {"GRI-Mech 3.0": ((34.6636, 34.95), (24.15, 24.40)),
                "Glarborg 2018": ((34.80, 35.00), (24.18, 24.34))}
OUT = LAPTOP / "minimal_test" / "limitation_figures"
CHECK_GRID = LAPTOP / "verified_ranges_check"


def fine_map(pool, name):
    """Write the miss in uncertainties of each measurement on the fine grid, and compare it with the check grid."""
    problem = pr.problem_of(name, PARAMETER_ROWS, MEASUREMENT_ROWS)
    a = np.linspace(problem.low[0], problem.high[0], MAP_POINTS)
    b = np.linspace(problem.low[1], problem.high[1], MAP_POINTS)
    points = np.array([[x, y] for x in a for y in b])
    miss = (pr.misses(pool, problem, points) / problem.u).reshape(MAP_POINTS, MAP_POINTS, len(problem.u))
    np.savez(OUT / f"fine_map_{problem.stem}.npz", a=a, b=b, miss=miss, u=problem.u)
    check = np.load(CHECK_GRID / f"grid_{problem.stem}.npz")
    difference = np.nanmax(np.abs(miss[::3, ::3] - check["miss"]))
    print(f"{name}: fine map written; largest difference from the check grid {difference:.2e} u", flush=True)


def zoom_map(pool, name):
    """Write the miss in uncertainties of each measurement on the zoom grid of a mechanism."""
    problem = pr.problem_of(name, PARAMETER_ROWS, MEASUREMENT_ROWS)
    (a_low, a_high), (b_low, b_high) = ZOOM_WINDOWS[name]
    a = np.linspace(max(a_low, problem.low[0]), a_high, ZOOM_POINTS)
    b = np.linspace(b_low, b_high, ZOOM_POINTS)
    points = np.array([[x, y] for x in a for y in b])
    miss = (pr.misses(pool, problem, points) / problem.u).reshape(ZOOM_POINTS, ZOOM_POINTS, len(problem.u))
    np.savez(OUT / f"zoom_map_{problem.stem}.npz", a=a, b=b, miss=miss, u=problem.u)
    print(f"{name}: zoom map written", flush=True)


def curvature_step(pool):
    """Write the direct and the linear misses along one stage 0 step from the low corner of ln k0(Ar) where the
    stage 0 walk of GRI-Mech 3.0 stopped."""
    name = "GRI-Mech 3.0"
    stem = core.core_file(name).stem
    group = np.load(STAGE_0 / f"{stem}_group.npz")
    problem = pr.problem_of(name, group["parameter_rows"], group["measurement_rows"][group["group"]])
    corners = np.load(STAGE_0 / f"{stem}_corners.npz")
    row = int(np.flatnonzero((corners["parameter"] == 0) & (corners["side"] == 1))[0])
    p = corners["corner"][row]
    miss = pr.misses(pool, problem, p)[0]
    S = pr.slopes(pool, problem, p, miss)
    step = walk_to_corners.corner_step(problem, miss, S, p, 0, 1, walk_to_corners.FIRST_RADIUS,
                                       np.zeros(len(miss)))
    fraction = np.linspace(0.0, 1.0, CURVATURE_POINTS)
    direct = pr.misses(pool, problem, p + fraction[:, None] * step)
    linear = miss[None, :] + fraction[:, None] * (S @ step)[None, :]
    central = miss[None, :] + fraction[:, None] * (pr.central_slopes(pool, problem, p) @ step)[None, :]
    np.savez(OUT / "curvature_step.npz", point=p, step=step, fraction=fraction, direct=direct, linear=linear,
             central=central,
             u=problem.u, measurement_rows=problem.measurements.index.to_numpy(), radius=walk_to_corners.FIRST_RADIUS)
    print(f"{name}: curvature step from {p}, step {step}; at the end of the step: linear miss / u "
          f"{linear[-1] / problem.u}, direct miss / u {direct[-1] / problem.u}", flush=True)


def recorded_search(pool, name):
    """Run the search of step 8, part 1 from the published point, and write each of its rounds."""
    problem = pr.problem_of(name, PARAMETER_ROWS, MEASUREMENT_ROWS)
    rounds, original_step = [], group_search.largest_group_step
    state = {}

    def recording_step(miss, S, u, step_low, step_high):
        step, predicted = original_step(miss, S, u, step_low, step_high)
        state.update(step=step, predicted=predicted)
        return step, predicted

    def recording_log(text):
        print(f"{name}:{text}", flush=True)
        if "predicted" in text:
            before = np.array(state["point"])
            rounds.append({"before_ln_k0": before[0], "before_ln_k": before[1],
                           "trial_ln_k0": before[0] + state["step"][0], "trial_ln_k": before[1] + state["step"][1],
                           "radius": float(text.split()[1].rstrip(":")), "predicted": state["predicted"],
                           "direct": int(text.split("direct ")[1].split()[0]), "kept": "not kept" not in text})
            if rounds[-1]["kept"]:
                state["point"] = before + state["step"]

    state["point"] = problem.published.copy()
    group_search.largest_group_step = recording_step
    try:
        last, _, history = group_search.search(pool, problem, log=recording_log)
    finally:
        group_search.largest_group_step = original_step
    table = pd.DataFrame(rounds)
    table.to_csv(OUT / f"search_{problem.stem}.csv", index=False, float_format=core.FULL_PRECISION)
    saved = np.load(LAPTOP / "minimal_test" / "hand" / f"{problem.stem}_group.npz")
    print(f"{name}: last point {last}, saved start {saved['start']}, history {history}", flush=True)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with fit_test.simulation_pool() as pool:
        for name in core.MECHANISMS:
            if not (OUT / f"search_{core.core_file(name).stem}.csv").exists():
                recorded_search(pool, name)
            if not (OUT / f"fine_map_{core.core_file(name).stem}.npz").exists():
                fine_map(pool, name)
            if name in ZOOM_WINDOWS and not (OUT / f"zoom_map_{core.core_file(name).stem}.npz").exists():
                zoom_map(pool, name)
        if not (OUT / "curvature_step.npz").exists():
            curvature_step(pool)


if __name__ == "__main__":
    main()
