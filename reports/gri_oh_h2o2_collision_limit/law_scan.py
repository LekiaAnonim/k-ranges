"""Search the published rate constants of the three mechanisms for every break of a law of the priors over the whole
temperature range of the laws, with the search of minimal/law_cuts.py (a 1 K grid and the peak between its
temperatures). The laws are the collision limit and the floor of the local temperature exponent, in both directions,
for each rate term of the hydrogen core (data/priors_laws.yaml).

The script writes law_scan.csv in this folder (one row for each law that breaks in a mechanism: the lowest and the
highest temperature of a break, the largest excess in ln k and the number of grid rows that break) and law_scan.json
(the temperature range, the number of laws and of rows of each mechanism, and the base-point moves of step 4).

Run (from k_ranges, in the ratecamp environment), after step 4 of the physical run with the laws:
    K_RANGES_JOB=minimal/jobs/physical_laws.yaml python -m reports.gri_oh_h2o2_collision_limit.law_scan
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from minimal import core
from minimal import law_cuts
from minimal import parameter_space as space
from minimal import priors as prior_laws
from minimal import temperature_range

HERE = Path(__file__).resolve().parent


def main():
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    t_lo, t_hi = temperature_range.law_range()
    summary = {"t_lo": t_lo, "t_hi": t_hi, "mechanisms": {}}
    tables = []
    for name in core.MECHANISMS:
        own = parameters[parameters[name].notna()]
        found = law_cuts.failures(name, parameters, own[name], own[name].to_numpy()[None, :])
        grid = prior_laws.rows_of(name, parameters, own.index.to_numpy(), own[name],
                                  temperature_step=law_cuts.SEARCH_STEP_K)
        summary["mechanisms"][name] = {"laws": len(set(grid.laws)), "rows": len(grid.h), "breaks": len(found)}
        if len(found):
            table = found.groupby("law").agg(lowest_K=("temperature_K", "min"), highest_K=("temperature_K", "max"),
                                             largest_excess=("excess", "max"), rows=("excess", "size"))
            tables.append(table.reset_index().assign(mechanism=name))
    moves = pd.read_csv(space.BASE_FILE)
    moved = moves[moves.change != 0]
    summary["base_moves"] = moved[["mechanism", "parameter_row", "key", "kind", "anchor_K", "published", "base",
                                   "change"]].to_dict(orient="records")
    scan = pd.concat(tables) if tables else pd.DataFrame()
    scan.to_csv(HERE / "law_scan.csv", index=False, float_format="%.10g")
    (HERE / "law_scan.json").write_text(json.dumps(summary, indent=1))
    print(scan.to_string(index=False))
    print(json.dumps(summary["mechanisms"], indent=1))


if __name__ == "__main__":
    main()
