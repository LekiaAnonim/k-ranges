"""This is the check of step 6: the misses of all measurements at the published point of each mechanism.

1. Each measurement of results/measurements.csv must have one result in each file of step 6.
2. At the points of the step-5 check (results/simulate/check.csv), the delays of step 6 must equal the delays of step 5
   within SAME_LIMIT, because the code and the point are the same.
The check also reports, without a limit: for each mechanism and source, the number of points, the number that fit,
and the median, the lowest and the highest miss in measurement uncertainties (2σ); the points that fit in no
mechanism; and the worst points.
Run fit_test.py first. This check writes results/fit_test/by_source.csv.
usage (from k_ranges): python -m checks.check_fit_test
"""
import numpy as np
import pandas as pd

from minimal import core
from minimal import fit_test
from minimal import simulate

SAME_LIMIT = 1e-9
WORST = 12


def main():
    measurements = pd.read_csv(core.MEASUREMENTS)
    tables = {name: pd.read_csv(fit_test.OUT / f"{core.core_file(name).stem}.csv", index_col="row")
              for name in core.MECHANISMS}
    step5 = pd.read_csv(simulate.OUT / "check.csv")
    for name, table in tables.items():
        complete = table.index.sort_values().equals(measurements.index)
        reference = step5[step5.mechanism == name]
        merged = reference.merge(table.rename(columns={"delay_s": "measured_s"}), suffixes=("_step5", ""),
                                 on=["source", "temperature_K", "measured_s"])
        miss = float(np.max(np.abs(merged.simulated_s / merged.simulated_s_step5 - 1)))
        print(f"{name}: one result per measurement -> {'pass' if complete else 'FAIL'}; the {len(merged)} points of the "
              f"step-5 check: largest relative difference {miss:.1e} -> {'pass' if miss <= SAME_LIMIT else 'FAIL'}")

    rows = []
    for name, table in tables.items():
        for source, part in table.groupby("source"):
            misses = part.miss_in_uncertainties
            rows.append({"mechanism": name, "source": source, "points": len(part), "fit": int(part.fits.sum()),
                         "not ok": int((part.status != "ok").sum()), "median": misses.median(),
                         "lowest": misses.min(), "highest": misses.max()})
    by_source = pd.DataFrame(rows)
    by_source.to_csv(fit_test.OUT / "by_source.csv", index=False)
    print("\nreported, not a limit: the miss in measurement uncertainties (2σ; positive: the simulated delay is "
          "longer), "
          "by source")
    print(by_source.pivot(index="source", columns="mechanism", values=["fit", "median"]).round(2).to_string())
    print("points:", by_source.groupby("source").points.first().to_dict())

    fits = pd.DataFrame({name: table.fits for name, table in tables.items()})
    print(f"\npoints that fit in every mechanism: {int(fits.all(axis=1).sum())}; in no mechanism: "
          f"{int((~fits.any(axis=1)).sum())} of {len(fits)}")
    worst = pd.concat([table.assign(mechanism=name) for name, table in tables.items()], ignore_index=True)
    worst = worst.loc[worst.miss_in_uncertainties.abs().sort_values(ascending=False).index].head(WORST)
    print(f"\nthe {WORST} worst misses:")
    print(worst[["mechanism", "source", "temperature_K", "pressure_Pa", "signal_target", "signal_type", "delay_s",
                 "simulated_s", "miss_in_uncertainties"]].round(3).to_string())


if __name__ == "__main__":
    main()
