"""The rate constant of OH + H2O2 -> H2O + HO2 in the three mechanisms, and the Lennard-Jones collision rate constant
of OH and H2O2.

Each mechanism gives the rate constant as the sum of two duplicate Arrhenius terms. The terms come from the core files
of the physical run (results_physical/core/<mechanism>.yaml), in SI units: A in m3/kmol/s and Ea in J/kmol. This module
returns k in cm3/mol/s. The collision rate constant uses the formula and the Lennard-Jones parameters of the
collision-limit prior (minimal/priors.py and data/priors.yaml), through capped_rate.collision_rate_si.
"""
from pathlib import Path

import numpy as np
import yaml

from reports.gri_oh_h2o2_collision_limit import capped_rate

HERE = Path(__file__).resolve().parent
K_RANGES = HERE.parents[1]
CORES = K_RANGES / "results_physical" / "core"
PRIORS_FILE = K_RANGES / "data" / "priors.yaml"
EQUATION = "H2O2 + OH <=> H2O + HO2"
HO2_OH = "HO2 + OH <=> H2O + O2"            # the second reaction of GRI-Mech 3.0 above the collision limit
MECHANISMS = {"GRI-Mech 3.0": "GRI-Mech_3.0", "Burke H2": "Burke_H2", "Glarborg 2018": "Glarborg_2018"}
GAS_CONSTANT = 8314.462618        # J/kmol/K
SI_TO_CGS = 1.0e3                 # m3/kmol/s to cm3/mol/s
MOLAR_MASS = {"OH": 17.00734, "H2O2": 34.01468, "HO2": 33.00674}   # g/mol


def terms_of(mechanism):
    """Return the Arrhenius terms [(A, b, Ea), ...] of the reaction in a mechanism, in SI units."""
    document = yaml.safe_load((CORES / f"{MECHANISMS[mechanism]}.yaml").read_text())
    terms = [tuple(float(r["rate-constant"][key]) for key in ("A", "b", "Ea"))
             for r in document["reactions"] if r["equation"] == EQUATION]
    if len(terms) != 2:
        raise ValueError(f"{mechanism}: expected two duplicate terms of {EQUATION}, found {len(terms)}")
    return terms


def entries_of(mechanism, equation):
    """Return the Arrhenius terms [(A, b, Ea), ...] of every entry of a reaction in a mechanism (one entry, or the
    duplicate entries), in SI units."""
    document = yaml.safe_load((CORES / f"{MECHANISMS[mechanism]}.yaml").read_text())
    terms = [tuple(float(r["rate-constant"][key]) for key in ("A", "b", "Ea"))
             for r in document["reactions"] if r["equation"] == equation]
    if not terms:
        raise ValueError(f"{mechanism}: no entry of {equation}")
    return terms


def term_values(terms, temperatures):
    """Return k of each term (terms x temperatures) in cm3/mol/s."""
    t = np.asarray(temperatures, dtype=float)
    return np.array([a * t ** b * np.exp(-ea / (GAS_CONSTANT * t)) * SI_TO_CGS for a, b, ea in terms])


def rate(mechanism, temperatures):
    """Return k = k1 + k2 of a mechanism in cm3/mol/s."""
    return term_values(terms_of(mechanism), temperatures).sum(axis=0)


def lennard_jones():
    """Return (sigma_AB in angstrom, epsilon_AB/k_B in K, reduced mass in g/mol) of OH and H2O2, with the combining
    rules of the collision-limit prior: sigma_AB = (sigma_A + sigma_B)/2, epsilon_AB = sqrt(epsilon_A epsilon_B)."""
    given = yaml.safe_load(PRIORS_FILE.read_text())["lennard_jones"]
    oh, h2o2 = given["OH"], given["H2O2"]
    sigma = (oh["sigma_angstrom"] + h2o2["sigma_angstrom"]) / 2
    epsilon = float(np.sqrt(oh["epsilon_over_k_K"] * h2o2["epsilon_over_k_K"]))
    mu = MOLAR_MASS["OH"] * MOLAR_MASS["H2O2"] / (MOLAR_MASS["OH"] + MOLAR_MASS["H2O2"])
    return sigma, epsilon, mu


def pair_collision_rate(first, second, temperatures):
    """Return the Lennard-Jones collision rate constant Z_LJ(T) of two species in cm3/mol/s, with the combining rules
    and the Lennard-Jones table of the collision-limit prior."""
    given = yaml.safe_load(PRIORS_FILE.read_text())["lennard_jones"]
    a, b = given[first], given[second]
    sigma = (a["sigma_angstrom"] + b["sigma_angstrom"]) / 2
    epsilon = float(np.sqrt(a["epsilon_over_k_K"] * b["epsilon_over_k_K"]))
    mu = MOLAR_MASS[first] * MOLAR_MASS[second] / (MOLAR_MASS[first] + MOLAR_MASS[second])
    t = np.asarray(temperatures, dtype=float)
    return capped_rate.collision_rate_si(t, sigma, epsilon, mu) * SI_TO_CGS


def collision_rate(temperatures):
    """Return the Lennard-Jones collision rate constant Z_LJ(T) of OH and H2O2 in cm3/mol/s."""
    sigma, epsilon, mu = lennard_jones()
    t = np.asarray(temperatures, dtype=float)
    return capped_rate.collision_rate_si(t, sigma, epsilon, mu) * SI_TO_CGS


def crossing_temperature(mechanism, low=800.0, high=3000.0):
    """Return the temperature at which k of a mechanism reaches Z_LJ, or None when it stays below in [low, high]."""
    from scipy.optimize import brentq
    gap = lambda t: np.log(rate(mechanism, [t])[0]) - np.log(collision_rate([t])[0])
    if gap(high) <= 0:
        return None
    return float(brentq(gap, low, high))
