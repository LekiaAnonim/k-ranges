"""This is the check of step 3: it checks each core with the ATcT enthalpies of formation.

1. For each species, H(298.15 K) must equal the value of results/thermo/changes.csv (ATcT, or the own value) within
   ENTHALPY_LIMIT, and S and Cp at CHECK_TEMPERATURES must equal those of the step-2 core within SAME_LIMIT.
2. The forward rate constants must equal those of the step-2 core within SAME_LIMIT, because only the reverse rates
   change.
3. The check reports the effect, which is not a limit. It calculates the delay (check_core.delay) with the step-2 core
   and with the ATcT core at the point of median temperature of each source, and it gives the change of ln τ in
   measurement uncertainties (2σ)
   of that point.
Run thermo.py first. This check writes results/thermo/check.csv.
usage (from k_ranges): python -m checks.check_thermo
"""
import cantera as ct
import numpy as np
import pandas as pd

from checks import check_core
from minimal import core
from minimal import thermo

ENTHALPY_LIMIT = 1.0                                        # J/mol
SAME_LIMIT = 1e-9                                           # relative
CHECK_TEMPERATURES = (300.0, 1000.0, 2500.0)                # K


def species_misses(name, old, new, changes):
    """Return the largest miss of H(298.15 K) in J/mol, and the largest relative misses of S and Cp,
    over the species of a mechanism."""
    used = changes[changes.mechanism == name].set_index("species")["used_dfH_kJ_per_mol"]
    enthalpy = max(abs(new.species(n).thermo.h(thermo.REFERENCE_TEMPERATURE) / 1e3 - used[n] * 1e3) for n in new.species_names)
    entropy_cp = max(abs(getattr(new.species(n).thermo, f)(t) / getattr(old.species(n).thermo, f)(t) - 1)
                     for n in new.species_names for t in CHECK_TEMPERATURES for f in ("s", "cp"))
    return enthalpy, entropy_cp


def rate_miss(old, new):
    """Return the largest relative difference between the forward rate constants of the old and the new
    mechanism at 1500 K and 1 atm."""
    for gas in (old, new):
        gas.TPX = 1500.0, ct.one_atm, np.ones(gas.n_species) / gas.n_species
    return float(np.max(np.abs(new.forward_rate_constants / old.forward_rate_constants - 1)))


def main():
    changes = pd.read_csv(thermo.OUT / "changes.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    points = measurements.loc[measurements.groupby("source")["temperature_K"].apply(lambda t: (t - t.median()).abs().idxmin())]
    rows = []
    for name in core.MECHANISMS:
        old, new = ct.Solution(str(core.core_file(name))), ct.Solution(str(thermo.OUT / core.core_file(name).name))
        enthalpy, entropy_cp = species_misses(name, old, new, changes)
        rates = rate_miss(old, new)
        print(f"{name}: H(298.15 K) miss {enthalpy:.2e} J/mol -> {'pass' if enthalpy <= ENTHALPY_LIMIT else 'FAIL'}; "
              f"S, Cp miss {entropy_cp:.1e} -> {'pass' if entropy_cp <= SAME_LIMIT else 'FAIL'}; "
              f"forward k miss {rates:.1e} -> {'pass' if rates <= SAME_LIMIT else 'FAIL'}", flush=True)
        for _, point in points.iterrows():
            old_delay, new_delay = check_core.delay(old, point), check_core.delay(new, point)
            rows.append({"mechanism": name, "source": point.source, "temperature_K": point.temperature_K,
                         "pressure_atm": point.pressure_Pa / 101325, "uncertainty_2sigma": point.uncertainty_2sigma, "core_delay_s": old_delay,
                         "atct_delay_s": new_delay, "change_ln": np.log(new_delay / old_delay),
                         "change_in_uncertainties": np.log(new_delay / old_delay) / point.uncertainty_2sigma})
    check = pd.DataFrame(rows)
    check.to_csv(thermo.OUT / "check.csv", index=False)
    for name, part in check.groupby("mechanism", sort=False):
        worst = part.loc[part["change_in_uncertainties"].abs().idxmax()]
        print(f"  {name}: largest delay change {worst.change_ln:+.4f} in ln = {worst.change_in_uncertainties:+.3f} "
              f"measurement uncertainty (2σ) "
              f"({worst.source}, {worst.temperature_K:.0f} K, {worst.pressure_atm:.3g} atm)")


if __name__ == "__main__":
    main()
