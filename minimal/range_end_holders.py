"""Find the measurements and the laws that hold one end of a verified range.

An end of a verified range (step 9) is a point where every measurement of the group fits: |miss_i| <= u_i. At that
point, this module computes the slopes S = d miss / d p by central differences (2n direct simulations of the group),
and solves the linear program of direction_walk.holding_measurements: move the parameter further in the direction of
the end, while |miss + S s| <= u, the point stays in the allowed box, and the rows of the priors hold. The dual value
of a band is the change of the largest step when u_i becomes larger by one unit. A measurement with a dual value that
is not zero holds the end in the linear model. A row of the priors with a dual value that is not zero is a law that
holds the end. A parameter at its allowed limit also holds the end.

The linear model is exact only near the end. The largest step of the program tells how far the linear model can move
the parameter further; a value near zero means that the end is held at the end point.

The module reads <out>/<stem>_verified.csv and <out>/<stem>_verified_points.npz of the job in K_RANGES_JOB, and writes
<out>/end_holders/<stem>_row<row>_<end>.csv with one line for each measurement on its edge or with a dual value.
run (from k_ranges): K_RANGES_JOB=JOB python -m minimal.range_end_holders --row 35 --end low [--mechanism NAME ...]
"""
import argparse
import time

import numpy as np
import pandas as pd

from minimal import core
from minimal import direction_walk as dw
from minimal import fit_test
from minimal import job
from minimal import problem as pr
from minimal import walk_to_corners as wc

EDGE = 0.98          # |miss| / u at or above this value is on the edge of the uncertainty


def end_point(out, problem, row, end):
    """Return the point and the misses of the verified end of a parameter row ('low' or 'high')."""
    verified = pd.read_csv(out / f"{problem.stem}_verified.csv").set_index("parameter_row")
    saved = np.load(out / f"{problem.stem}_verified_points.npz")
    index = int(verified.loc[row, f"{end}_point"])
    return saved["point"][index], saved["miss"][index], index


def holders(name, row, end, out):
    """Return the table of the measurements that are on the edge or hold the end, the rows of the priors that hold
    it, the parameters at an allowed limit, the largest further step of the linear model and the number of
    simulations."""
    problem, _ = wc.group_problem(name, out)
    rows = list(problem.rows)
    if row not in rows:
        raise SystemExit(f"{name}: parameter row {row} is not active")
    k = rows.index(row)
    p, miss, index = end_point(out, problem, row, end)
    if not pr.fits(miss, problem).all():
        raise SystemExit(f"{name}: the verified {end} end of row {row} does not fit the group")
    direction = np.zeros(len(rows))
    direction[k] = -1.0 if end == "low" else 1.0
    with fit_test.simulation_pool() as pool:
        S = pr.central_slopes(pool, problem, p)
    further, duals, prior_duals, at_limit = dw.holding_measurements(problem, miss, S, p, direction)
    ratio = np.abs(miss) / problem.u
    keep = (ratio >= EDGE) | (np.abs(duals) > 1e-9)
    m = problem.measurements
    table = pd.DataFrame({
        "measurement_row": m.index[keep], "source": m.source[keep].to_numpy(),
        "temperature_K": m.temperature_K[keep].to_numpy(), "pressure_atm": m.pressure_Pa[keep].to_numpy() / 101325,
        "mixture": m.mixture[keep].to_numpy(), "miss": miss[keep], "u": problem.u[keep],
        "miss_over_u": miss[keep] / problem.u[keep], "slope": S[keep, k], "dual": duals[keep]})
    table["holds"] = np.abs(table.dual) > 1e-9
    table["size_of_dual"] = table.dual.abs()
    table = table.sort_values(["holds", "size_of_dual"], ascending=False).drop(columns="size_of_dual")
    G_rows = np.flatnonzero(np.abs(prior_duals) > 1e-9)
    limits = [(int(problem.rows[j]), "low" if at_limit[j] < 0 else "high") for j in np.flatnonzero(at_limit)]
    return table, G_rows, prior_duals, limits, further, index, len(rows) * 2


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--row", type=int, required=True, help="the parameter row of parameters.csv")
    parser.add_argument("--end", choices=("low", "high"), required=True)
    parser.add_argument("--mechanism", nargs="*", default=None, help="default: every selected mechanism")
    options = parser.parse_args()
    names = options.mechanism or job.setting("run", "selected_mechanisms")
    out = job.OUT
    folder = out / "end_holders"
    folder.mkdir(exist_ok=True)
    for name in names:
        began = time.perf_counter()
        table, G_rows, prior_duals, limits, further, index, simulations = holders(name, options.row, options.end, out)
        stem = core.core_file(name).stem
        table.to_csv(folder / f"{stem}_row{options.row}_{options.end}.csv", index=False)
        held = table[table.holds]
        print(f"{name}: row {options.row}, {options.end} end (verified point {index}); {simulations} simulations in "
              f"{time.perf_counter() - began:.0f} s; the linear model moves the parameter {further:.4f} further; "
              f"{len(held)} measurements hold the end, {int((~table.holds).sum())} more are on the edge; "
              f"rows of the priors that hold it: {list(G_rows)}; parameters at an allowed limit: {limits}", flush=True)
        for _, r in held.iterrows():
            print(f"{name}:   row {r.measurement_row} {r.source}, {r.temperature_K:.0f} K, {r.pressure_atm:.2f} atm, "
                  f"miss/u {r.miss_over_u:+.3f}, slope {r.slope:+.3f}, dual {r.dual:.4f}", flush=True)


if __name__ == "__main__":
    main()
