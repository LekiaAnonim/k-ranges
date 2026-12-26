"""A check of the collision limit in GRI-Mech 3.0 that needs only Cantera and SciPy, for readers outside the k-ranges
code. It uses the gri30.yaml file that Cantera ships, and the Lennard-Jones parameters of its transport data.

For OH + H2O2 -> H2O + HO2 and HO2 + OH -> H2O + O2, it prints the temperature at which k (the sum of the duplicate
entries) equals the Lennard-Jones collision rate constant Z, and k/Z at four temperatures. Z uses the collision
integral of Neufeld, Janzen and Aziz, J. Chem. Phys. 57 (1972) 1100. It also prints A and Ea/R of the two GRI terms of
OH + H2O2, for comparison with the fit of Hippler, Neunaber and Troe, J. Chem. Phys. 103 (1995) 3510,
doi:10.1063/1.470235: k = 1.7e18 exp(-14800 K/T) + 2.0e12 exp(-215 K/T) cm3/mol/s for 240 to 1700 K.

Run: python standalone_check.py
"""
import numpy as np, cantera as ct
from scipy.optimize import brentq

gas = ct.Solution("gri30.yaml")
NA, kB = 6.02214076e23, 1.380649e-23

def k(equation, T):          # sum of the duplicate entries, cm3/mol/s
    gas.TP = T, ct.one_atm
    i = [j for j, r in enumerate(gas.reactions()) if r.equation == equation]
    return gas.forward_rate_constants[i].sum() * 1e3

def Z(a, b, T):              # Lennard-Jones collision rate from GRI's transport data, cm3/mol/s
    ta, tb = gas.species(a).transport, gas.species(b).transport
    sigma = (ta.diameter + tb.diameter) / 2                      # m
    eps = np.sqrt(ta.well_depth * tb.well_depth) / kB            # K
    ma, mb = gas.molecular_weights[[gas.species_index(a), gas.species_index(b)]]
    mu = ma * mb / (ma + mb) / 1e3 / NA                          # kg
    Ts = T / eps                                                 # Omega(2,2)*, Neufeld et al. 1972
    omega = 1.16145 * Ts**-0.14874 + 0.52487 * np.exp(-0.77320 * Ts) + 2.16178 * np.exp(-2.43787 * Ts)
    return NA * np.pi * sigma**2 * np.sqrt(8 * kB * T / (np.pi * mu)) * omega * 1e6

for eq, a, b in [("H2O2 + OH <=> H2O + HO2", "OH", "H2O2"), ("HO2 + OH <=> H2O + O2", "OH", "HO2")]:
    cross = brentq(lambda T: np.log(k(eq, T) / Z(a, b, T)), 1000, 3065)
    print(f"{eq}: k = Z at {cross:.0f} K;", ", ".join(f"k/Z({T} K) = {k(eq, T) / Z(a, b, T):.2f}" for T in (1680, 2554, 3000, 3065)))

for r in gas.reactions():
    if r.equation == "H2O2 + OH <=> H2O + HO2":
        print(f"GRI term: A = {r.rate.pre_exponential_factor * 1e3:.3g} cm3/mol/s, Ea/R = {r.rate.activation_energy / ct.gas_constant:.0f} K")
