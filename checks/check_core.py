"""This is the check of step 2: the core of each mechanism must give the same ignition delay as the full
mechanism.

At one measured point of each source (the point of median temperature), the core file of core.py and the full
mechanism must give the same delay within CHECK_LIMIT. The delay is the time when the OH mole fraction rises fastest in
a closed adiabatic vessel. This delay checks only the cut; it is not the simulator of step 5.
The full mechanism here has all the species that are made of the elements of the mixtures (Ar, H, N, O), and the
reactions among them. Every other reaction has a species with another element (C, He) on each side. These species
stay at zero, thus the rates of these reactions are zero, and this model is the full mechanism for the measured
mixtures.
Run core.py first. This check writes results/core/check.csv.
usage (from k_ranges): python -m checks.check_core
"""
import json

import cantera as ct
import numpy as np
import pandas as pd

from minimal import core

CHECK_LIMIT = 0.005                                         # the core and the full mechanism agree within 0.5 % in the delay


def steepest_oh_rise(gas, state, oh, end_time, largest_step=None):
    """Return the time when the OH mole fraction rises fastest in a closed adiabatic vessel that
    starts at state (T, p, X), integrated to end_time. If largest_step is given, the solver takes steps of at most that
    length, with tight tolerances."""
    gas.TPX = state
    reactor = ct.IdealGasReactor(gas)
    network = ct.ReactorNet([reactor])
    if largest_step:
        network.rtol, network.atol, network.max_time_step = 1e-12, 1e-22, largest_step
    times, oh_values = [0.0], [reactor.thermo.X[oh]]
    while network.time < end_time:
        network.step()
        times.append(network.time)
        oh_values.append(reactor.thermo.X[oh])
    times, oh_values = np.array(times), np.array(oh_values)
    return float(times[1:][np.argmax(np.diff(oh_values) / np.diff(times))])


def delay(gas, point):
    """Return the time when the OH mole fraction rises fastest in a closed adiabatic vessel at the state of a
    measured point. A rough run to 1 s finds this time. Then a fine run to twice the rough delay, on steps of at most
    1/2000 of it (0.05 %), gives the delay. With the default steps of the solver alone, the delays of two equal
    mechanisms differ by up to 0.2 %. With the fine run, they differ by up to 0.05 % (0.03 % for Burke H2, where the
    core and the full mechanism are equal)."""
    by_formula = {core.formula(gas.species(n)): n for n in gas.species_names}
    state = point.temperature_K, point.pressure_Pa, {by_formula[f]: x for f, x in json.loads(point.mixture).items()}
    oh = gas.species_index(by_formula["OH"])
    rough = steepest_oh_rise(gas, state, oh, 1.0)
    return steepest_oh_rise(gas, state, oh, 2 * rough, largest_step=rough / 2000)


def full_model(name, mixtures):
    """Return the full mechanism for the measured mixtures. It has all the species that are made of the
    elements of the mixtures."""
    elements = core.elements_of(ct.Species.list_from_file(str(core.source_file(name))), mixtures)
    return core.model(name, lambda s: set(s.composition) <= elements)


def main():
    measurements = pd.read_csv(core.MEASUREMENTS)
    mixtures = core.mixture_species(measurements)
    points = measurements.loc[measurements.groupby("source")["temperature_K"].apply(lambda t: (t - t.median()).abs().idxmin())]
    rows = []
    for name in core.MECHANISMS:
        small, full = ct.Solution(str(core.core_file(name))), full_model(name, mixtures)
        print(f"{name}: core {small.n_species} species, {small.n_reactions} reactions | full {full.n_species} species, "
              f"{full.n_reactions} reactions | check at {len(points)} points", flush=True)
        for _, point in points.iterrows():
            core_delay, full_delay = delay(small, point), delay(full, point)
            rows.append({"mechanism": name, "source": point.source, "temperature_K": point.temperature_K,
                         "pressure_atm": point.pressure_Pa / 101325, "core_delay_s": core_delay, "full_delay_s": full_delay,
                         "difference": core_delay / full_delay - 1})
    check = pd.DataFrame(rows)
    check.to_csv(core.OUT / "check.csv", index=False)
    for name, part in check.groupby("mechanism", sort=False):
        worst = part.loc[part["difference"].abs().idxmax()]
        print(f"  {name}: largest |core / full - 1| = {abs(worst.difference):.4%} ({worst.source}, {worst.temperature_K:.0f} K, "
              f"{worst.pressure_atm:.3g} atm) -> {'pass' if part['difference'].abs().max() <= CHECK_LIMIT else 'FAIL'}")


if __name__ == "__main__":
    main()
