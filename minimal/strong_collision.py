"""The strong-collision limit of the low-pressure rate constant k0 of a polyatomic dissociation (law A4 of priors.py).

The limiting low-pressure rate constant of a thermal dissociation is (Troe, J. Phys. Chem. 83, 114 (1979), eq 1;
Troe, J. Chem. Phys. 66, 4758 (1977), eq 2.11):

    k0 = [M] beta_c Z_LJ {rho_vib,h(E0) kT / Q_vib} exp(-E0/kT) F_anh F_E F_rot F_rot,int F_corr

with the collision efficiency beta_c <= 1; with beta_c = 1 it is the strong-collision rate constant. Troe neglects
F_corr (1977, below eq 2.11), and so does this module. By the definition of F_E (1977 eq 2.7; 1979 eq 7),

    rho_vib,h(E0) kT F_E = integral from E0 to infinity of rho_vib,h(E) exp(-(E - E0)/kT) dE,

which this module calculates exactly for harmonic oscillators (a direct count of the states). Thus

    k0 / Z_LJ = beta_c x vibrational_part x F,    vibrational_part = exp(-E0/kT) / Q_vib x integral above,

with F = F_anh F_rot F_rot,int. The upper limit of F comes from the molecular data alone:
  F_rot     <= F_rot max (1979 eq 15b). By eq 14, F_rot = F_rot max (I+/I)/(I+/I - 1 + F_rot max), which is not
               larger than F_rot max when I+/I >= 1. The central value of F_rot needs the long-range potential of the
               two fragments (1979 eqs 16-23); Troe leaves this choice to "the taste and effort of the user" and gives
               a factor of 2 uncertainty. This module does not use the central value.
  F_anh     = [(s - 1)/(s - 3/2)]^m (1977 eq 5.4; 1979 eq 11). Troe takes m as the number of oscillators that
               disappear in the dissociation (1979, text after eq 11) and states that m is uncertain. F_anh increases
               with m, so the limit takes the largest value, m = s (every oscillator anharmonic). For m = 2 it uses
               the exact values of 1977 eq 5.3.
  F_rot,int <= 1.3 for each hindered rotor with a barrier above 4 kJ/mol, counted as an oscillator: Troe 1979, p 117,
               gives 1.1-1.3 at 1000-2000 K. A rotor with a lower barrier stops the calculation, because the papers
               give no bound for it.
Because a hindered rotor makes s uncertain by one, the limit takes the larger of F_anh F_rot max with and without the
hindered rotors among the oscillators. With beta_c = 1 and F at its upper limit,

    ln(k0 / Z_LJ) <= ln(vibrational_part x upper_factor) = ln_ceiling_over_collision_rate,

which is negative: the strong-collision limit is below the collision limit of law A2 by this amount.

The theory is for polyatomic molecules: F_anh of eq 11 is not defined for s = 1, so a diatomic dissociation has no
limit here. Eq 15b is for a nonlinear molecule; the calculation stops for a linear one.

The dissociations and all molecular data come from a constants file (data/molecular_constants.yaml); this module has no
data of its own except the constants that Troe prints in the papers above.
"""
import re
from functools import lru_cache
from math import gamma, pi
from pathlib import Path

import numpy as np
import yaml

SECOND_RADIATION_CONSTANT_CM_K = 1.438776877      # hc/k in cm K
CM_PER_KJ_PER_MOL = 83.5934722                    # 1 kJ/mol in cm-1
# Troe, J. Phys. Chem. 83, 114 (1979), p 117: a hindered rotor with a barrier V0 > 4 kJ/mol is an oscillator with an
# individual anharmonicity contribution of about 1.1-1.3 at 1000-2000 K (H2O2 among the examples).
HINDERED_ROTOR_BARRIER_MIN_KJ = 4.0
HINDERED_ROTOR_FACTOR_MAX = 1.3
# The state count goes up to E0 + COUNT_SPAN_KT kT at the highest temperature; the weight exp(-60) of the states above
# is below 1e-26.
COUNT_SPAN_KT = 60


def constants_of(path):
    """Return the dissociations and the molecular data of a constants file."""
    return yaml.safe_load(Path(path).read_text())


def atoms_of(formula):
    """Return the number of atoms of a formula such as H2O2."""
    return sum(int(count or 1) for _, count in re.findall(r"([A-Z][a-z]?)(\d*)", formula))


def frequencies_of(name, molecules):
    """Return the frequencies (cm-1) of a molecule after a check that their number is 3n - 6 (3n - 5 if the molecule
    is linear, 0 for an atom)."""
    molecule = molecules[name]
    frequencies = list(molecule.get("frequencies_cm") or [])
    n = atoms_of(name)
    expected = 0 if n == 1 else 3 * n - (5 if molecule.get("linear") else 6)
    if len(frequencies) != expected:
        raise ValueError(f"{name} has {len(frequencies)} frequencies; a molecule of {n} atoms has {expected}")
    return frequencies


@lru_cache(maxsize=32)
def harmonic_counts(frequencies, top):
    """Return the number of states of the harmonic oscillators with the frequencies (a tuple, cm-1, rounded to
    integers) in each 1 cm-1 interval from 0 to top - 1, measured from the zero-point level: the direct count of Beyer
    and Swinehart."""
    counts = np.zeros(top)
    counts[0] = 1.0
    for nu in (int(round(f)) for f in frequencies):
        for start in range(nu, top, nu):
            stop = min(start + nu, top)
            counts[start:stop] += counts[start - nu:stop - nu]
    counts.flags.writeable = False
    return counts


def vibrational_part(counts, e0, temperature):
    """Return exp(-E0/kT) / Q_vib x the integral of rho(E) exp(-(E - E0)/kT) from E0, Q_vib, and the integral, for the
    direct count counts (1 cm-1 grain) and E0 in cm-1. Q_vib is the sum over the counted states."""
    kt = temperature / SECOND_RADIATION_CONSTANT_CM_K
    energies = np.arange(len(counts))
    q_vib = np.sum(counts * np.exp(-energies / kt))
    above = energies >= e0
    integral = np.sum(counts[above] * np.exp(-(energies[above] - e0) / kt))
    return np.exp(-e0 / kt) / q_vib * integral, q_vib, integral


def whitten_rabinovitch_a(energy, frequencies):
    """Return the Whitten-Rabinovitch correction a(E) = 1 - beta w (Troe 1979, eq 6), with E_z = (1/2) sum h nu_i
    (Troe 1977, below eq 4.2) and energy and frequencies in cm-1:
        log w = -1.0506 (E/E_z)^0.25 at E > E_z;   w^-1 = 5 (E/E_z) + 2.73 (E/E_z)^0.5 + 3.51 at E < E_z;
        beta = (s - 1)^2 sum nu_i^2 / (s (sum nu_i)^2).
    log is the logarithm to base 10."""
    nu = np.asarray(frequencies, dtype=float)
    s = len(nu)
    e_z = 0.5 * nu.sum()
    ratio = energy / e_z
    w = 10.0 ** (-1.0506 * ratio ** 0.25) if ratio > 1 else 1.0 / (5 * ratio + 2.73 * ratio ** 0.5 + 3.51)
    beta = (s - 1) ** 2 * np.sum(nu ** 2) / (s * nu.sum() ** 2)
    return 1.0 - beta * w


def anharmonicity_factor(s, m):
    """Return F_anh for m Morse oscillators with the dissociation energy E0 among s oscillators: for m = 2 and s = 2
    to 5 the values of Troe 1977, eq 5.3 (pi, 8 - 2 pi, 3 pi - 8, 208/15 - 4 pi), which Troe uses in Table I (1.72 for
    (3, 2)); otherwise [(s - 1)/(s - 3/2)]^m (1977, eq 5.4; 1979, eq 11)."""
    exact = {2: pi, 3: 8 - 2 * pi, 4: 3 * pi - 8, 5: 208 / 15 - 4 * pi}
    if m == 2 and s in exact:
        return exact[s]
    return ((s - 1) / (s - 1.5)) ** m


def disappearing_oscillators(molecule, products, molecules):
    """Return Troe's m for a dissociation: the oscillators of the molecule less the oscillators of the products
    (Troe 1979, text after eq 11). The reports print it; the upper limit uses m = s."""
    return len(frequencies_of(molecule, molecules)) - sum(
        n * len(frequencies_of(p, molecules)) for p, n in products.items())


def rotational_factor_max(frequencies, e0, temperature):
    """Return F_rot max = (s - 1)!/(s + 1/2)! [(E0 + a(E0) E_z)/kT]^(3/2) for a nonlinear molecule of s oscillators
    (Troe 1979, eq 15b), with E0 in cm-1. (s + 1/2)! is Gamma(s + 3/2)."""
    nu = np.asarray(frequencies, dtype=float)
    s = len(nu)
    e_z = 0.5 * nu.sum()
    kt = temperature / SECOND_RADIATION_CONSTANT_CM_K
    return gamma(s) / gamma(s + 1.5) * ((e0 + whitten_rabinovitch_a(e0, nu) * e_z) / kt) ** 1.5


def hindered_rotor_factor(name, molecule):
    """Return the upper limit of F_rot,int: HINDERED_ROTOR_FACTOR_MAX for each hindered rotor of the molecule, which
    must have a barrier above HINDERED_ROTOR_BARRIER_MIN_KJ (Troe 1979, p 117)."""
    factor = 1.0
    for rotor in molecule.get("hindered_rotors") or []:
        if rotor["barrier_kJ_per_mol"] <= HINDERED_ROTOR_BARRIER_MIN_KJ:
            raise ValueError(f"{name}: the rotor at {rotor['frequency_cm']} cm-1 has a barrier of "
                             f"{rotor['barrier_kJ_per_mol']} kJ/mol; there is no bound for a rotor with a barrier of "
                             f"{HINDERED_ROTOR_BARRIER_MIN_KJ} kJ/mol or less")
        factor *= HINDERED_ROTOR_FACTOR_MAX
    return factor


def upper_factor(name, molecule, frequencies, e0, temperature):
    """Return the upper limit of F_anh F_rot F_rot,int: the larger value of F_anh(s, m = s) F_rot max over the
    oscillator sets with and without the hindered rotors, times the upper limit of F_rot,int."""
    if molecule.get("linear"):
        raise ValueError(f"{name} is linear; there is only the F_rot max of a nonlinear molecule (eq 15b)")
    rotors = [r["frequency_cm"] for r in molecule.get("hindered_rotors") or []]
    sets = [frequencies] + ([[nu for nu in frequencies if nu not in rotors]] if rotors else [])
    best = max(anharmonicity_factor(len(f), len(f)) * rotational_factor_max(f, e0, temperature) for f in sets)
    return best * hindered_rotor_factor(name, molecule)


def threshold_energy(dissociation, constants):
    """Return E0 (cm-1) of a dissociation: the enthalpies of formation at 0 K of the products less that of the
    molecule."""
    formation = constants["enthalpy_of_formation_0K_kJ_per_mol"]
    products = dissociation["products"]
    e0_kj = sum(n * formation[p] for p, n in products.items()) - formation[dissociation["molecule"]]
    return e0_kj * CM_PER_KJ_PER_MOL


def ln_ceiling_over_collision_rate(dissociation, constants, temperatures):
    """Return ln(vibrational_part x upper_factor) of a dissociation at each temperature: the strong-collision upper
    limit of ln(k0 / Z_LJ)."""
    name = dissociation["molecule"]
    molecules = constants["molecules"]
    molecule = molecules[name]
    frequencies = frequencies_of(name, molecules)
    e0 = threshold_energy(dissociation, constants)
    t = np.atleast_1d(np.asarray(temperatures, dtype=float))
    top = int(e0) + int(COUNT_SPAN_KT * t.max() / SECOND_RADIATION_CONSTANT_CM_K)
    counts = harmonic_counts(tuple(frequencies), top)
    return np.array([np.log(vibrational_part(counts, e0, temperature)[0]
                            * upper_factor(name, molecule, frequencies, e0, temperature)) for temperature in t])
