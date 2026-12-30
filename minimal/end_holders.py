"""Find the measurements, the laws and the allowed limits that hold every end of the verified ranges.

For each end of each verified range, range_end_holders.holders computes the slopes S = d miss / d p at the end point
by central differences (2n direct simulations of the group) and solves the linear program of
direction_walk.holding_measurements. The program moves the parameter of the end further in its direction, and lets
every other parameter move too, while each measurement stays in its band (|miss + S s| <= u), each parameter stays in
its allowed range and each row of the priors holds. The dual value of a constraint is the change of the largest
further step when that constraint becomes one unit looser. A constraint with a dual value that is not zero holds the
end in the linear model:
  - a measurement holds the end when the dual value of its band is not zero;
  - a law holds the end when the dual value of its row of the priors is not zero. A row on a reverse rate constant
    acts through detailed balance (A1), because the code calculates each reverse rate constant as k / Kc;
  - a parameter that ends the step of the program on its allowed limit holds the end with that limit.
The largest further step of the program tells how far the linear model can move the parameter past the end. A value
near zero means that these constraints hold the end at the end point. The linear model is exact only near the end.

The module writes, in <out>/<folder>/ (default end_holders):
  - <mechanism>_row<row>_<side>.csv for each end: each measurement that is on its edge or holds the end, with its
    miss / u, its slope and its dual value (range_end_holders.holders);
  - <mechanism>_summary.csv: one line for each end, with the further step, the measurements, the law rows and the
    parameters at their limit that hold it.
An end with its file already in the folder is not computed again, thus a job that stopped can run again.
run (from k_ranges): K_RANGES_JOB=JOB python -m minimal.end_holders [--mechanism NAME ...] [--most-ends N] [--folder F]
on a cluster:       sbatch minimal/run_end_holders_mpi.slurm minimal/jobs/end_holders_a4_mpi.yaml
"""
import argparse
import time

import numpy as np
import pandas as pd

from minimal import core
from minimal import job
from minimal import range_end_holders as reh
from minimal import walk_to_corners as wc

DUAL_TOLERANCE = 1e-9        # a dual value larger than this in size is not zero (as range_end_holders.py)


def summary_line(name, problem, entry, side, result, seconds):
    """Return the summary of one end from the result of range_end_holders.holders."""
    table, G_rows, prior_duals, limits, further, index, slope_points = result
    held = table[table.holds]
    names = np.array(problem.prior_rows.names) if problem.prior_rows is not None else np.array([])
    rows = [f"{names[r]} (dual {prior_duals[r]:.4g})" for r in G_rows]
    return {
        "mechanism": name, "parameter_row": int(entry.parameter_row), "key": entry.key, "kind": entry.kind,
        "side": side, "verified_point": index, "further_step": further,
        "measurements_holding": len(held), "measurements_on_edge_not_holding": int((~table.holds).sum()),
        "measurement_list": "; ".join(
            f"{r.source} {r.temperature_K:.0f} K {r.pressure_atm:.2f} atm (miss/u {r.miss_over_u:+.4f}, "
            f"dual {r.dual:.4g})" for _, r in held.iterrows()),
        "law_rows_holding": len(rows), "law_list": "; ".join(rows),
        "reverse_law_rows_holding": sum(", reverse," in r for r in rows),
        "parameters_at_limit": "; ".join(f"{row} {limit}" for row, limit in limits),
        "own_limit_holds": any(row == int(entry.parameter_row) for row, _ in limits),
        "slope_points": slope_points, "simulations": slope_points * len(problem.u), "seconds": seconds}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mechanism", nargs="*", default=None, help="default: every selected mechanism")
    parser.add_argument("--most-ends", type=int, default=None, help="at most this number of ends of each mechanism "
                        "(a test)")
    parser.add_argument("--folder", default="end_holders", help="the folder in <out> for the results")
    options = parser.parse_args()
    selected = job.setting("run", "selected_mechanisms")
    names = options.mechanism or (list(job.JOB["mechanisms"]) if selected == "all" else selected)
    out = job.OUT
    folder = out / options.folder
    folder.mkdir(exist_ok=True)
    for name in names:
        problem, _ = wc.group_problem(name, out)
        stem = core.core_file(name).stem
        verified = pd.read_csv(out / f"{stem}_verified.csv")
        ends = [(entry, side) for _, entry in verified.iterrows() for side in ("low", "high")][:options.most_ends]
        summary_file = folder / f"{stem}_summary.csv"
        lines = pd.read_csv(summary_file).to_dict("records") if summary_file.exists() else []
        done = {(line["parameter_row"], line["side"]) for line in lines}
        for entry, side in ends:
            row = int(entry.parameter_row)
            end_file = folder / f"{stem}_row{row}_{side}.csv"
            if (row, side) in done and end_file.exists():
                continue
            began = time.perf_counter()
            result = reh.holders(name, row, side, out)
            seconds = time.perf_counter() - began
            result[0].to_csv(end_file, index=False)
            lines = [line for line in lines if (line["parameter_row"], line["side"]) != (row, side)]
            lines.append(summary_line(name, problem, entry, side, result, seconds))
            pd.DataFrame(lines).to_csv(summary_file, index=False)
            line = lines[-1]
            print(f"{name}: row {row} {side} end: {line['measurements_holding']} measurements, "
                  f"{line['law_rows_holding']} law rows and the limits [{line['parameters_at_limit']}] hold it; "
                  f"the linear model moves it {line['further_step']:.2e} further; {line['slope_points']} points x "
                  f"{len(problem.u)} measurements in {seconds:.0f} s", flush=True)
        table = pd.DataFrame(lines)
        if len(table):
            print(f"{name}: {len(table)} ends; measurements that hold an end: {table.measurements_holding.min()} to "
                  f"{table.measurements_holding.max()}; ends that a law holds: {int((table.law_rows_holding > 0).sum())}"
                  f"; ends that the own limit holds: {int(table.own_limit_holds.sum())}; largest further step "
                  f"{table.further_step.max():.2e}", flush=True)


if __name__ == "__main__":
    main()
