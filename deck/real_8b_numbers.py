"""This script compares the two step-8b laptop tests on the real data: the axis region (results/surrogate_test) and the
ridge region (results/surrogate_test_ridge), for the hand-worked example deck (build_hand_example.js).

For each mechanism and region shape it reports: the number of samples and the largest number of parameters at one
point; the sampler and the kept fraction of rejection; the held-back error of the surrogates in measurement
uncertainties (largest, median, and the number of measurements above the 0.1 limit of step 8b); the error at the start
point of step 8a; and the sources with the most measurements above the limit. Every number comes from the
<mechanism>_surrogates.npz files and the check.csv of check_surrogate.py.
This script writes deck/hand_example/real_8b.json.
usage: python real_8b_numbers.py   (from k_ranges/deck, after both tests and their checks)
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import core                                          # noqa: E402

LIMIT = 0.1
TESTS = {"axis": core.HERE / "results" / "surrogate_test", "ridge": core.HERE / "results" / "surrogate_test_ridge"}


def main():
    result = {}
    for shape, folder in TESTS.items():
        check = pd.read_csv(folder / "check.csv")
        for name in core.MECHANISMS:
            model = np.load(folder / f"{core.core_file(name).stem}_surrogates.npz")
            samples = np.load(folder / f"{core.core_file(name).stem}_samples.npz")
            rows = check[check.mechanism == name]
            above = rows.held_back_error > LIMIT
            result.setdefault(name, {})[shape] = {
                "samples": int(len(samples["x"])),
                "largest_at_point": int(model["at_point"].sum(axis=1).max()),
                "sampler": str(model["sampler"]) if "sampler" in model.files else "Sobol",
                "kept_fraction": float(model["kept_fraction"]),
                "held_back_largest": float(rows.held_back_error.max()),
                "held_back_median": float(rows.held_back_error.median()),
                "above_limit": int(above.sum()),
                "measurements": int(len(rows)),
                "start_point_largest": float(rows.start_point_error.max()),
                "worst_sources": rows[above].source.value_counts().head(3).to_dict()}
    (HERE / "hand_example" / "real_8b.json").write_text(json.dumps(result, indent=1))
    for name, shapes in result.items():
        for shape, r in shapes.items():
            print(f"{name}, {shape}: {r['samples']} samples ({r['sampler']}, kept {r['kept_fraction']:.1e}); held-back "
                  f"largest {r['held_back_largest']:.2f} u, median {r['held_back_median']:.3f} u, above {LIMIT} u at "
                  f"{r['above_limit']} of {r['measurements']}; start point {r['start_point_largest']:.2f} u")


if __name__ == "__main__":
    main()
