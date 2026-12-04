"""This script simulates all measurements directly at random points of the allowed box, for Part 1 of the deck
("Sample the allowed box").

The points are uniform in the allowed box of the active parameters of the step-8a laptop test (active limit
TEST_ACTIVE_LIMIT). The other parameters stay at their published values, as in the test. Each point is one direct
simulation of every measurement with the code of step 8a (fit_test.ln_delays). The script writes
deck/hand_example/box_samples_<mechanism>.npz after each batch of points, so a stopped run continues from the file.
usage: python box_samples.py [--points N]   (from k_ranges/deck)
"""
import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from minimal import core  # noqa: E402
from minimal import fit_test  # noqa: E402
from minimal import parameter_space as space  # noqa: E402
from minimal import sensitivities as sens  # noqa: E402

OUT = HERE / "hand_example"
TEST_ACTIVE_LIMIT = 5.0                              # the active limit of the step-8a laptop test
POINTS = 100                                         # random points for each mechanism
BATCH = 4                                            # points simulated between two saves
SEED = 2026


def sample_file(name):
    """Return the file of the random points of a mechanism."""
    return OUT / f"box_samples_{core.core_file(name).stem}.npz"


def main(count):
    OUT.mkdir(exist_ok=True)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    ln_measured = np.log(measurements.delay_s.to_numpy())
    with ProcessPoolExecutor(max_workers=fit_test.WORKERS) as pool:
        for name in core.MECHANISMS:
            rows = sens.active_rows(name, TEST_ACTIVE_LIMIT)
            low, high = parameters.allowed_low[rows].to_numpy(), parameters.allowed_high[rows].to_numpy()
            values = low + (high - low) * np.random.default_rng(SEED).random((count, len(rows)))
            path = sample_file(name)
            misses = np.full((count, len(measurements)), np.nan)
            done, batch_seconds = 0, []
            if path.exists():
                saved = np.load(path)
                if np.array_equal(saved["rows"], rows) and np.allclose(saved["values"][:len(saved["misses"])],
                                                                       values[:len(saved["misses"])]):
                    done = len(saved["misses"])
                    misses[:done] = saved["misses"]
                    batch_seconds = list(saved["batch_seconds"]) if "batch_seconds" in saved else []
            for start in range(done, count, BATCH):
                began = time.perf_counter()
                stop = min(count, start + BATCH)
                points = [fit_test.point_of(parameters, name, rows, v) for v in values[start:stop]]
                misses[start:stop] = fit_test.ln_delays(pool, name, points, measurements) - ln_measured[None, :]
                batch_seconds.append(time.perf_counter() - began)
                np.savez(path, rows=rows, values=values[:stop], misses=misses[:stop], batch_seconds=batch_seconds,
                         workers=fit_test.WORKERS)
                print(f"{name}: {stop} of {count} points ({batch_seconds[-1]:.0f} s for this batch)", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--points", type=int, default=POINTS)
    main(parser.parse_args().points)
