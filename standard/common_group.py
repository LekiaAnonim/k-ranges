"""Step 8c finds the shared group: the largest set of single measurements that fit in every mechanism, each mechanism
at its own point. It also finds a start point of each mechanism for the shared group and the region of step 8b.

The groups of step 8a are different in each mechanism (in the laptop test, 413, 420 and 420 measurements, and 387 in
all three). A range of a smaller group is wider, because it has fewer conditions. Thus step 11 compares only ranges of
the same group, and this step finds that group. Each mechanism has its own point, because the mechanisms have
different parameters; no parameter value is shared here.

The method is the search of step 8a (start_point.search) on all mechanisms together: one step for each mechanism and
one flag for each measurement, which must fit in every mechanism. The search starts at the start points of step 8a,
where every measurement in all the groups of step 8a fits, and the first round uses the sensitivities of step 8a at
these points. Thus the shared group is never smaller than the set of measurements in all the groups of step 8a. The
joint program is harder than one of step 8a; thus each program has a time limit of MILP_SECONDS. Then the start point
of each mechanism moves to the middle of the shared group (start_point.moved_to_middle). The shared group is the set
of measurements that fit in every mechanism at the final points; as in step 8a, the move can add measurements.

The region of step 8b for each mechanism is the ridge region of the shared group at its start point
(region.ridge_region), made larger along each direction so that it also contains the start point of step 8a.
Thus one region holds the start points of both groups of a mechanism.

Run start_point.py first. This step writes, in the same form as step 8a, thus steps 8b, 9 and 10 read it with
--region: <out>/start_point.csv, <out>/group.csv (in_group <mechanism> is the shared group in every mechanism, miss
<mechanism> is the miss at the start point, in_own_group <mechanism> is the group of step 8a),
<out>/ridge_<mechanism>.npz (also with own_start and the region of the shared group alone) and
<out>/sensitivities_<mechanism>.npz. It writes <out>/state.npz after each round (a stopped run continues from it; a
finished search is not done again).
usage (from k_ranges): python -m standard.common_group [MECHANISM ...] [--from DIR] [--out DIR]
       defaults: every mechanism, results/start_point, results/common_group
       test:     python -m standard.common_group --from results/start_point_test --out results/common_group_test
"""
import argparse
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from minimal import core
from minimal import fit_test
from minimal import parameter_space as space
from standard import region
from standard import start_point as sp

OUT = core.RESULTS / "common_group"
MILP_SECONDS = 900                      # the joint program is harder than one of step 8a (300 s): in a test, 300 s
                                        # left a gap of 17 % at the radius 0.3


def mechanism_of(name, parameters, from_dir):
    """Return the mechanism of the search: the active parameters and the allowed box of step 8a, and its start point
    of step 8a as the start of the search."""
    ridge = np.load(from_dir / f"ridge_{core.core_file(name).stem}.npz")
    return sp.Mechanism(name, ridge["parameter_rows"], parameters.kind[ridge["parameter_rows"]].to_numpy(),
                        ridge["allowed_low"], ridge["allowed_high"], ridge["start"])


def region_with_own_start(Vt, z_low, z_high, own_start, start, width):
    """Return the low and the high end of z along each direction, made larger where needed so that the region also
    contains the start point of step 8a (z = Vt ((own_start - start) / width))."""
    z_own = Vt @ ((own_start - start) / width)
    return np.minimum(z_low, z_own), np.maximum(z_high, z_own)


def main(names, from_dir, out):
    if len(names) < 2:
        raise SystemExit("the shared group needs two or more mechanisms")
    out.mkdir(parents=True, exist_ok=True)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    u = measurements.uncertainty_2sigma.to_numpy()
    own_groups = pd.read_csv(from_dir / "group.csv", index_col="row")
    mechanisms = [mechanism_of(name, parameters, from_dir) for name in names]
    in_all_own = np.logical_and.reduce([own_groups[f"in_group {name}"].to_numpy(bool) for name in names])
    first_slopes = []                                        # S of step 8a at its start points, for the first round
    for m in mechanisms:
        saved = np.load(from_dir / f"sensitivities_{m.stem}.npz")
        first_slopes.append(saved["start_S"] if np.array_equal(saved["start_values"], m.start) else None)
    with ProcessPoolExecutor(max_workers=fit_test.WORKERS) as pool:
        values, current, radius, history, gaps = sp.search(pool, mechanisms, parameters, measurements,
                                                           out / "state.npz", first_slopes, "shared group",
                                                           MILP_SECONDS)
        group = sp.fits_in_every(current, u)
        for k, m in enumerate(mechanisms):
            S = sp.sensitivities_at(pool, m.name, parameters, m.rows, m.kinds, values[k], current[k], measurements,
                                    out / f"sensitivities_{m.stem}.npz", "end")
            values[k], current[k] = sp.moved_to_middle(pool, parameters, measurements, m, values[k], current[k], S,
                                                       group, radius)
        group = sp.fits_in_every(current, u)
        table = []
        group_table = measurements[["source", "temperature_K", "pressure_Pa", "uncertainty_2sigma"]].copy()
        for k, m in enumerate(mechanisms):
            S = sp.sensitivities_at(pool, m.name, parameters, m.rows, m.kinds, values[k], current[k], measurements,
                                    out / f"sensitivities_{m.stem}.npz", "start")
            Vt, singular, z_low_shared, z_high_shared = region.ridge_region(current[k][group], S[group], u[group],
                                                                            m.low - values[k], m.high - values[k])
            z_low, z_high = region_with_own_start(Vt, z_low_shared, z_high_shared, m.start, values[k],
                                                  m.high - m.low)
            growth = np.max((z_high - z_low) / (z_high_shared - z_low_shared))
            np.savez(out / f"ridge_{m.stem}.npz", parameter_rows=m.rows, start=values[k], allowed_low=m.low,
                     allowed_high=m.high, Vt=Vt, singular=singular, z_low=z_low, z_high=z_high,
                     z_low_shared=z_low_shared, z_high_shared=z_high_shared, own_start=m.start)
            table.append(pd.DataFrame({"mechanism": m.name, "parameter_row": m.rows, "key": parameters.key[m.rows],
                                       "kind": m.kinds, "anchor_K": parameters.anchor_K[m.rows],
                                       "published": parameters.loc[m.rows, m.name], "start": values[k],
                                       "own_start": m.start, "allowed_low": m.low, "allowed_high": m.high}))
            group_table[f"in_group {m.name}"] = group
            group_table[f"miss {m.name}"] = current[k]
            group_table[f"in_own_group {m.name}"] = own_groups[f"in_group {m.name}"].to_numpy(bool)
            print(f"{m.name}: to contain the start point of step 8a, the region becomes at most {growth:.2f} times "
                  f"longer along one direction", flush=True)
    pd.concat(table).to_csv(out / "start_point.csv", index=False, float_format=core.FULL_PRECISION)
    group_table.to_csv(out / "group.csv", index_label="row", float_format=core.FULL_PRECISION)
    print(f"the shared group has {int(group.sum())} of {len(group)} measurements ({int(in_all_own.sum())} are in all "
          f"the groups of step 8a; {int((in_all_own & group).sum())} of them are in the shared group); measurements "
          f"that fit in every mechanism by kept round {history}; solver gap by kept round "
          f"{np.round(gaps, 3).tolist()}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mechanisms", nargs="*", default=list(core.MECHANISMS))
    parser.add_argument("--from", dest="from_dir", type=lambda path: core.HERE / path, default=sp.OUT)
    parser.add_argument("--out", type=lambda path: core.HERE / path, default=OUT)
    arguments = parser.parse_args()
    main(arguments.mechanisms, arguments.from_dir, arguments.out)
