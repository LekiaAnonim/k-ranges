"""This script computes the numbers of the storyboard "own shape + cubic offset" (build_offset_deck.js).

This storyboard describes the design of step 4 before 2026-11-19: four anchors and a cubic offset. Step 4 now uses
three anchors and an Arrhenius-form change, thus this script and the deck must be updated before they run again.

Every number comes from the code and the result files of step 4: parameter_space.published_ln_k,
polynomial_through_anchors and ln_k_offset, and results/parameters/parameters.csv, check.csv and shapes.csv. The
example rate is H2O2 + OH <=> H2O + HO2 of GRI-Mech 3.0, which has two duplicate Arrhenius terms. The example point
puts the own values of Burke H2 on the anchors of GRI.
This script writes deck/offset_numbers.json.
usage: python deck/offset_numbers.py   (from k_ranges/)
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import core  # noqa: E402
import parameter_space as space  # noqa: E402

KEY, KIND, MECHANISM, OTHER = "H2O2 + OH <=> H2O + HO2", "ln k", "GRI-Mech 3.0", "Burke H2"
GRID_POINTS = 300
CAL = 4.184                                                  # J per cal


def main():
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    reactions = pd.read_csv(core.OUT / "reactions.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    rate = parameters[(parameters.key == KEY) & (parameters.kind == KIND)]
    anchors = rate["anchor_K"].to_numpy()
    own, other = rate[MECHANISM].to_numpy(), rate[OTHER].to_numpy()
    t_low, t_high = measurements["temperature_K"].min(), measurements["temperature_K"].max()
    grid = 1 / np.linspace(1 / t_low, 1 / t_high, GRID_POINTS)

    gas, key_reactions = space.load_core_with_atct(MECHANISM), space.core_reactions_by_key(reactions, MECHANISM)[KEY]
    own_curve = space.published_ln_k(gas, key_reactions, KEY, KIND, grid)
    terms = []
    for i, _ in key_reactions:
        r = gas.reaction(i)
        a, n, e = r.rate.pre_exponential_factor, r.rate.temperature_exponent, r.rate.activation_energy
        terms.append({"equation": r.equation, "A_cm3_mol_s": a * space.SI_TO_CM_MOL, "n": n, "Ea_cal_mol": e / 1000 / CAL,
                      "ln_k": list(np.log(np.array([r.rate(t) for t in grid]) * space.SI_TO_CM_MOL))})

    cubic = space.polynomial_through_anchors(anchors, own, grid)
    miss = cubic - own_curve
    worst = int(np.argmax(np.abs(miss)))
    more_anchors = {}
    for count in (5, 6, 7):
        more = 1 / np.linspace(1 / t_low, 1 / t_high, count)
        fit = space.polynomial_through_anchors(more, space.published_ln_k(gas, key_reactions, KEY, KIND, more), grid)
        more_anchors[count] = float(np.max(np.abs(fit - own_curve)))

    offset = space.ln_k_offset(anchors, other, own, grid)
    moved = own_curve + offset
    other_gas, other_key_reactions = space.load_core_with_atct(OTHER), space.core_reactions_by_key(reactions, OTHER)[KEY]
    other_curve = space.published_ln_k(other_gas, other_key_reactions, KEY, KIND, grid)
    gap = moved - other_curve
    gap_worst = int(np.argmax(np.abs(gap)))

    ln_k = parameters[parameters.kind.str.startswith("ln ") & ~parameters.kind.str.contains("/")]
    check = pd.read_csv(space.OUT / "check.csv")
    shapes = pd.read_csv(space.OUT / "shapes.csv")
    numbers = {
        "key": KEY, "mechanism": MECHANISM, "other_mechanism": OTHER, "units": rate["units"].iloc[0],
        "t_low": float(t_low), "t_high": float(t_high), "grid_K": list(grid),
        "anchors_K": list(anchors), "own": list(own), "other": list(other), "difference": list(other - own),
        "own_curve": list(own_curve), "terms": terms,
        "cubic": list(cubic), "cubic_miss": float(miss[worst]), "cubic_miss_K": float(grid[worst]),
        "own_at_miss": float(own_curve[worst]), "cubic_at_miss": float(cubic[worst]),
        "more_anchors": more_anchors,
        "offset": list(offset), "moved": list(moved), "other_curve": list(other_curve),
        "gap": float(gap[gap_worst]), "gap_K": float(grid[gap_worst]),
        "check": {"file_miss": float(check.file_miss.max()), "through_point_miss": float(check.through_point_miss.max()),
                  "rates_per_mechanism": int(check.groupby("mechanism").size().iloc[0])},
        "shapes": shapes.to_dict(orient="records"),
        # the deck is about the ln k dials only (not the collider ratios or F_cent)
        "parameter_count": int(len(ln_k)), "rate_count": int(ln_k.groupby(["key", "kind"]).ngroups),
    }
    (HERE / "offset_numbers.json").write_text(json.dumps(numbers, indent=1))
    print(f"own at anchors {np.round(own, 3)}; {OTHER} {np.round(other, 3)}; difference {np.round(other - own, 3)}")
    print(f"pure cubic miss {miss[worst]:+.3f} at {grid[worst]:.0f} K; more anchors {more_anchors}")
    print(f"same anchor values, {MECHANISM} shape vs {OTHER}: {gap[gap_worst]:+.3f} at {grid[gap_worst]:.0f} K")
    for t in terms:
        print(f"  {t['equation']}: A {t['A_cm3_mol_s']:.3e}, n {t['n']}, Ea {t['Ea_cal_mol']:.0f} cal/mol")


if __name__ == "__main__":
    main()
