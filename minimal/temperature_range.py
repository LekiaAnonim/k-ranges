"""The temperature range of the simulations, on which the physical laws must hold.

Each simulation is adiabatic and at constant volume. It starts at the initial temperature of its measurement, and the
reactions heat the gas toward the temperature of the equilibrium state at the same internal energy and volume. Thus a
simulation uses the rate constants at every temperature between these two temperatures. All simulations together use
the range

    T_lo = min_i T_i(initial),    T_hi = max_i T_i(equilibrium),

with the maximum over the measurements and over the mechanisms (each core with the ATcT enthalpies of step 3). No
simulation uses a rate constant outside this range, thus the measurements give no information there.

Step 4 writes results/parameters/temperature_range.csv: one row per measurement, with its initial temperature and its
equilibrium temperature in each mechanism. The priors read T_lo and T_hi from this file (law_range).
"""
import json

import numpy as np
import pandas as pd

from minimal import parameter_space as space

FILE_NAME = "temperature_range.csv"


def equilibrium_temperature(gas, measurement):
    """Return the temperature (K) of the equilibrium state at the internal energy and the volume of the initial state
    of one measurement (a row of results/measurements.csv)."""
    mixture = {space.species_name(gas, s): x for s, x in json.loads(measurement.mixture).items()}
    gas.TPX = measurement.temperature_K, measurement.pressure_Pa, mixture
    gas.equilibrate("UV")
    return gas.T


def equilibrium_table(measurements, gases):
    """Return one row per measurement: its row in the measurements table, its initial temperature and its equilibrium
    temperature in each mechanism (gases maps a mechanism to its Cantera solution)."""
    table = pd.DataFrame({"row": measurements.index, "initial_K": measurements.temperature_K.to_numpy()})
    for name, gas in gases.items():
        table[f"equilibrium_K {name}"] = [equilibrium_temperature(gas, m) for _, m in measurements.iterrows()]
    return table


def range_of(table):
    """Return (T_lo, T_hi) of an equilibrium table: the lowest initial temperature and the highest equilibrium
    temperature over the measurements and the mechanisms."""
    equilibrium = table[[c for c in table.columns if c.startswith("equilibrium_K ")]].to_numpy()
    return float(table.initial_K.min()), float(equilibrium.max())


def law_range():
    """Return (T_lo, T_hi) from the file of step 4."""
    path = space.OUT / FILE_NAME
    if not path.exists():
        raise SystemExit(f"{path} does not exist: run step 4 again, it writes the temperature range of the laws")
    return range_of(pd.read_csv(path))


def grid(t_lo, t_hi, step):
    """Return the temperatures T_lo, T_lo + step, ... and T_hi as the last temperature. The last step is shorter
    than step when (T_hi - T_lo) is not a whole number of steps."""
    inner = np.arange(t_lo, t_hi, step)
    return np.append(inner, t_hi) if t_hi - inner[-1] > 1e-9 * step else inner
