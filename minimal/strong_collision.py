"""The strong-collision limit of the low-pressure rate constant k0 of a polyatomic dissociation (law A4 of priors.py).

The limiting low-pressure rate constant of a thermal dissociation is (Troe, J. Phys. Chem. 83, 114 (1979), eq 1;
Troe, J. Chem. Phys. 66, 4758 (1977), eqs 2.11 and 9.4):

    k0 = [M] beta_c Z_LJ {rho_vib,h(E0) kT / Q_vib} exp(-E0/kT) F_anh F_E F_rot F_rot,int F_corr

with the collision efficiency beta_c <= 1; with beta_c = 1 it is the strong-collision rate constant. Troe neglects
F_corr (1977, below eq 2.11), and so does this module. By the definition of F_E (1977 eq 2.7; 1979 eq 7),

    rho_vib,h(E0) kT F_E = integral from E0 to infinity of rho_vib,h(E) exp(-(E - E0)/kT) dE,

which this module calculates exactly for harmonic oscillators (a direct count of the states). Thus

    k0 / Z_LJ = beta_c x vibrational_part x F,    vibrational_part = exp(-E0/kT) / Q_vib x integral above,

with F = F_anh F_rot F_rot,int. The upper limit of F comes from the molecular data alone:
  F_rot     <= F_rot max: eq 15a of Troe 1979 for a linear molecule, F_rot max = (1/s) (E0 + a(E0) E_z)/kT, and eq 15b
               for a nonlinear molecule, F_rot max = (s - 1)!/(s + 1/2)! [(E0 + a(E0) E_z)/kT]^(3/2). By eq 14,
               F_rot = F_rot max (I+/I)/(I+/I - 1 + F_rot max), which is not larger than F_rot max when I+/I >= 1.
  F_anh     = [(s - 1)/(s - 3/2)]^m (1977 eq 5.4; 1979 eq 11). Troe takes m as the number of oscillators that
               disappear in the dissociation and states that m is uncertain. F_anh increases with m, so the limit takes
               m = s. For m = 2 it uses the exact values of 1977 eq 5.3.
  F_rot,int  for the internal rotors (Troe 1977, Sec. VIII). For one hindered rotor with the potential
               V(chi) = (V0/2)(1 - cos n chi) and the reduced moment of inertia I_m, eq 8.16 gives
                 F_rot,int = (s - 1)!/(s - 1/2)! X^(1/2) [1 - exp(-E0/(s V0))]
                             x {[1 - exp(-kT/V0)]^1.2 + exp(-1.2 kT/V0) / (sqrt(2 pi I_m kT/hbar^2)
                                (1 - exp[-sqrt(n^2 hbar^2 V0 / (2 I_m (kT)^2))]))}^-1,
               with X = (E0 + a(E0) E_z)/kT and s the number of harmonic oscillators without the rotors; at
               E0/V0 <= 3 the bracket [1 - exp(-E0/(s V0))] is that of eq 8.9a. The free rotor (eq 8.17) is
               (s - 1)!/(s - 1/2)! X^(1/2), and the torsional oscillator (eq 8.18) is (1/s) (E0 + a(E0) E_z)
               [1 - exp(-h nu_tors/kT)]/(h nu_tors). For r rotors the factors multiply, with the factorial ratio
               (s - 1)!/(s + r/2 - 1)! (text after eq 8.17), and with (s - 1)!/(s + r - 1)! when the rotors are
               strongly hindered (torsional oscillators).
Troe 1977 (text after eq 8.18) states that F_rot,int > F_tors > F_free at low T and F_tors > F_rot,int > F_free at
high T. Thus F_rot,int is not larger than the larger of eq 8.16 and eq 8.18. The upper limit takes, for each rotor,
the larger of the hindered-rotor, free-rotor and torsional-oscillator forms, with the factorial ratio of that choice.
It also takes the treatment in which every mode, the torsions included, is a harmonic oscillator of the exact count.
Thus a molecule has two treatments, and the limit is the larger of them:
  - all oscillators: s = all modes, vibrational_part of all modes, F = F_anh(s) F_rot max(s);
  - rotors: s = the modes without the rotors, vibrational_part of these modes, F = F_anh(s) F_rot max(s) F_rot,int.
Without internal rotors, the two treatments are the same. With beta_c = 1 and F at its upper limit,

    ln(k0 / Z_LJ) <= max over the treatments of ln(vibrational_part x F) = ln_ceiling_over_collision_rate,

which is negative: the strong-collision limit is below the collision limit of law A2 by this amount.

The theory is for polyatomic molecules: F_anh of eq 11 is not defined for s = 1, so a diatomic dissociation has no
limit here, and the calculation stops for one. The theory also gives no rule for a molecule with several product
channels; each dissociation of the constants file is one channel.

The dissociations and all molecular data come from a constants file (data/molecular_constants.yaml); this module has no
data of its own except the physical constants and the constants that Troe prints in the papers above. check_constants
checks a constants file before any calculation and names each missing or wrong entry.

The geometry of a molecule (atom, linear or nonlinear) comes from its number of atoms and its number of frequencies
(geometry_of). A flag linear in the constants file is optional; the calculation does not use it, and the module
reports a flag that does not agree (flag_disagreements). check_transport_geometry
compares the geometry with the geometry index of transport data and reports a disagreement: the table of published transport files that the
constants file names (transport_geometry_file), or the transport data of one mechanism.
"""
import re
import warnings
from functools import lru_cache
from math import gamma, pi
from pathlib import Path

import numpy as np
import yaml

SECOND_RADIATION_CONSTANT_CM_K = 1.438776877      # hc/k in cm K
CM_PER_KJ_PER_MOL = 83.5934722                    # 1 kJ/mol in cm-1
PLANCK_J_S = 6.62607015e-34
SPEED_OF_LIGHT_CM_S = 2.99792458e10
ATOMIC_MASS_KG = 1.66053906660e-27
# The rotational constant B = hbar^2/(2 I) = h/(8 pi^2 c I) in cm-1 is ROTATIONAL_CONSTANT_CM_AMU_A2 / (I in amu A^2).
ROTATIONAL_CONSTANT_CM_AMU_A2 = PLANCK_J_S / (8 * pi ** 2 * SPEED_OF_LIGHT_CM_S * ATOMIC_MASS_KG * 1e-20)
# Troe 1977, text after eq 8.16: at E0/V0 <= 3 the bracket of eq 8.9b is replaced by that of eq 8.9a.
LOW_BARRIER_RATIO = 3.0
# The state count goes up to E0 + COUNT_SPAN_KT kT at the highest temperature; the weight exp(-60) of the states above
# is below 1e-26.
COUNT_SPAN_KT = 60
ROTOR_KEYS = ("frequency_cm", "barrier_kJ_per_mol", "symmetry_number", "reduced_moment_amu_A2")


def constants_of(path):
    """Return the dissociations and the molecular data of a constants file, after check_constants. When the file names
    a table of published geometries (transport_geometry_file, a path from the folder of the constants file, made by
    transport_geometry.py), check_transport_geometry also compares each molecule with that table."""
    path = Path(path)
    constants = yaml.safe_load(path.read_text())
    check_constants(constants)
    if constants.get("transport_geometry_file"):
        table = path.parent / constants["transport_geometry_file"]
        check_transport_geometry(constants, published_geometry(table), f"the published files of {table.name}")
    return constants


def elements_of(formula):
    """Return the number of atoms of each element of a formula such as H2O2, as a dict."""
    counts = {}
    for symbol, count in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        counts[symbol] = counts.get(symbol, 0) + int(count or 1)
    return counts


def atoms_of(formula):
    """Return the number of atoms of a formula such as H2O2."""
    return sum(elements_of(formula).values())


def geometry_of(name, molecules):
    """Return the geometry of a molecule (atom, linear or nonlinear) from its number of atoms n and its number of
    frequencies: an atom has none, a molecule of two atoms is linear, and a molecule of n >= 3 atoms is linear when it
    has 3n - 5 frequencies and nonlinear when it has 3n - 6. Stop when the number fits neither. The flag linear of the
    constants file does not change the result; flag_disagreements reports a flag that does not agree with it."""
    if name not in molecules:
        raise ValueError(f"the constants file has no entry for {name} under molecules")
    molecule = molecules[name] or {}
    count = len(molecule.get("frequencies_cm") or [])
    n = atoms_of(name)
    if n == 1:
        geometry, allowed = "atom", {0: "atom"}
    elif n == 2:
        geometry, allowed = "linear", {1: "linear"}
    else:
        allowed = {3 * n - 5: "linear", 3 * n - 6: "nonlinear"}
        geometry = allowed.get(count)
    if count not in allowed:
        expected = " or ".join(f"{k} ({v})" for k, v in allowed.items())
        raise ValueError(f"{name} has {count} frequencies; a molecule of {n} atoms has {expected}")
    return geometry


def flag_disagreements(constants):
    """Return a message for each molecule of a constants file whose flag linear does not agree with geometry_of. The
    calculation uses the geometry of geometry_of."""
    molecules = constants.get("molecules") or {}
    messages = []
    for name, molecule in molecules.items():
        molecule = molecule or {}
        if "linear" not in molecule:
            continue
        geometry = geometry_of(name, molecules)
        if geometry != "atom" and bool(molecule["linear"]) != (geometry == "linear"):
            messages.append(f"{name}: the flag linear: {molecule['linear']} does not agree with its "
                            f"{len(molecule.get('frequencies_cm') or [])} frequencies for {atoms_of(name)} atoms; "
                            f"the calculation uses {geometry}")
    return messages


def frequencies_of(name, molecules):
    """Return the frequencies (cm-1) of a molecule after geometry_of has checked their number."""
    geometry_of(name, molecules)
    return list((molecules[name] or {}).get("frequencies_cm") or [])


def published_geometry(path):
    """Return {species in capital letters: {geometry: number of files}} from a table of transport_geometry.py."""
    import pandas as pd
    table = pd.read_csv(path)
    found = {}
    for row in table.itertuples():
        found.setdefault(str(row.species).upper(), {})[row.geometry] = int(row.files)
    return found


def check_transport_geometry(constants, geometry, source):
    """Check the geometry of each molecule of a constants file against transport data and return the comparison as
    rows: species, geometry_of, the geometry that the most sources give, and the sources of each geometry.
    geometry is {species in capital letters: {geometry: number of sources}}; one mechanism gives one source per
    species, and the table of transport_geometry.py gives one source per file. The column agrees is false when the
    geometry of geometry_of is not the only geometry that the most sources give; the module then reports the
    disagreement as a warning and goes on with the geometry of geometry_of. A molecule that geometry does not name is
    not checked."""
    molecules = constants.get("molecules") or {}
    rows = []
    for name in molecules:
        counts = geometry.get(name.upper())
        if not counts:
            continue
        mine = geometry_of(name, molecules)
        most = max(counts, key=counts.get)
        agrees = mine == most and list(counts.values()).count(counts[most]) == 1
        rows.append({"species": name, "geometry_of": mine, "most_sources": most, "agrees": agrees,
                     "sources": ", ".join(f"{g} {n}" for g, n in sorted(counts.items(), key=lambda x: -x[1]))})
        if not agrees:
            warnings.warn(f"{name}: its frequencies give a {mine} molecule; the transport data of {source} give "
                          f"{rows[-1]['sources']}; the calculation uses {mine}", stacklevel=2)
    return rows


def rotors_of(name, molecules):
    """Return the internal rotors of a molecule after a check of their data: each rotor names its mode
    (frequency_cm, one of the frequencies of the molecule), its barrier V0 (kJ/mol, 0 for a free rotor), the number n
    of equivalent minima of its potential and its reduced moment of inertia I_m (amu A^2)."""
    molecule = molecules[name] or {}
    frequencies = list(frequencies_of(name, molecules))
    rotors = list(molecule.get("hindered_rotors") or [])
    for rotor in rotors:
        missing = [key for key in ROTOR_KEYS if key not in rotor]
        if missing:
            raise ValueError(f"{name}: a hindered rotor lacks {', '.join(missing)} (Troe 1977, eq 8.16 needs the barrier, "
                             "the number of equivalent minima and the reduced moment of inertia)")
        if rotor["frequency_cm"] not in frequencies:
            raise ValueError(f"{name}: the rotor mode {rotor['frequency_cm']} cm-1 is not among its frequencies")
        frequencies.remove(rotor["frequency_cm"])
        if rotor["barrier_kJ_per_mol"] < 0 or rotor["reduced_moment_amu_A2"] <= 0:
            raise ValueError(f"{name}: a rotor needs a barrier >= 0 and a reduced moment of inertia > 0")
        if int(rotor["symmetry_number"]) != rotor["symmetry_number"] or rotor["symmetry_number"] < 1:
            raise ValueError(f"{name}: the number of equivalent minima of a rotor is a positive integer")
    if rotors and geometry_of(name, molecules) != "nonlinear":
        raise ValueError(f"{name} is {geometry_of(name, molecules)} and has internal rotors")
    return rotors


def check_constants(constants):
    """Stop with a message for each problem of a constants file that a calculation would meet: a dissociation without
    a molecule, products, enthalpies of formation or element balance, a diatomic molecule, wrong frequencies or
    incomplete rotor data. Report (as a warning) each flag linear that does not agree with the frequencies."""
    molecules = constants.get("molecules") or {}
    formation = constants.get("enthalpy_of_formation_0K_kJ_per_mol") or {}
    for name in molecules:
        geometry_of(name, molecules)
    for message in flag_disagreements(constants):
        warnings.warn(message, stacklevel=2)
    for dissociation in constants.get("dissociations") or []:
        name, products = dissociation.get("molecule"), dissociation.get("products") or {}
        if not name or not products:
            raise ValueError(f"a dissociation needs a molecule and its products: {dissociation}")
        balance = {}
        for product, count in products.items():
            for element, n in elements_of(product).items():
                balance[element] = balance.get(element, 0) + count * n
        if balance != elements_of(name):
            raise ValueError(f"{name} -> {products}: the elements do not balance")
        missing = [s for s in [name, *products] if s not in formation]
        if missing:
            raise ValueError(f"{name}: no enthalpy of formation at 0 K for {', '.join(missing)}")
        if atoms_of(name) < 3:
            raise ValueError(f"{name} is diatomic; the theory gives no strong-collision limit for one oscillator "
                             "(F_anh of Troe 1979, eq 11, is not defined for s = 1)")
        frequencies_of(name, molecules)
        rotors_of(name, molecules)


@lru_cache(maxsize=64)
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


def reduced_energy(frequencies, e0, temperature):
    """Return X = (E0 + a(E0) E_z)/kT for the oscillators with the frequencies (cm-1) and E0 in cm-1."""
    nu = np.asarray(frequencies, dtype=float)
    return (e0 + whitten_rabinovitch_a(e0, nu) * 0.5 * nu.sum()) / (temperature / SECOND_RADIATION_CONSTANT_CM_K)


def anharmonicity_factor(s, m):
    """Return F_anh for m Morse oscillators with the dissociation energy E0 among s oscillators: for m = 2 and s = 2
    to 5 the values of Troe 1977, eq 5.3 (pi, 8 - 2 pi, 3 pi - 8, 208/15 - 4 pi), which Troe uses in Table I (1.72 for
    (3, 2)); otherwise [(s - 1)/(s - 3/2)]^m (1977, eq 5.4; 1979, eq 11)."""
    if s < 2:
        raise ValueError(f"F_anh is not defined for s = {s} oscillators (Troe 1979, eq 11)")
    exact = {2: pi, 3: 8 - 2 * pi, 4: 3 * pi - 8, 5: 208 / 15 - 4 * pi}
    if m == 2 and s in exact:
        return exact[s]
    return ((s - 1) / (s - 1.5)) ** m


def disappearing_oscillators(molecule, products, molecules):
    """Return Troe's m for a dissociation: the oscillators of the molecule less the oscillators of the products
    (Troe 1979, text after eq 11). The reports print it; the upper limit uses m = s."""
    return len(frequencies_of(molecule, molecules)) - sum(
        n * len(frequencies_of(p, molecules)) for p, n in products.items())


def rotational_factor_max_linear(frequencies, e0, temperature):
    """Return F_rot max = (1/s) (E0 + a(E0) E_z)/kT for a linear molecule of s oscillators (Troe 1979, eq 15a)."""
    return reduced_energy(frequencies, e0, temperature) / len(frequencies)


def rotational_factor_max_nonlinear(frequencies, e0, temperature):
    """Return F_rot max = (s - 1)!/(s + 1/2)! [(E0 + a(E0) E_z)/kT]^(3/2) for a nonlinear molecule of s oscillators
    (Troe 1979, eq 15b). (s + 1/2)! is Gamma(s + 3/2)."""
    s = len(frequencies)
    return gamma(s) / gamma(s + 1.5) * reduced_energy(frequencies, e0, temperature) ** 1.5


def rotational_factor_max(frequencies, e0, temperature, linear=False):
    """Return F_rot max of eq 15a (linear) or eq 15b (nonlinear) of Troe 1979."""
    if linear:
        return rotational_factor_max_linear(frequencies, e0, temperature)
    return rotational_factor_max_nonlinear(frequencies, e0, temperature)


def hindered_rotor_term(rotor, frequencies, e0, temperature):
    """Return the factor of one hindered rotor in eq 8.16 of Troe 1977 without the factorial ratio:
        X^(1/2) [bracket] / {[1 - exp(-kT/V0)]^1.2 + exp(-1.2 kT/V0) / (sqrt(pi kT/B) (1 - exp[-n sqrt(B V0)/kT]))},
    with X = (E0 + a(E0) E_z)/kT of the oscillators (frequencies), B = hbar^2/(2 I_m) in cm-1 (thus
    2 pi I_m kT/hbar^2 = pi kT/B and n^2 hbar^2 V0/(2 I_m (kT)^2) = n^2 B V0/(kT)^2), and the bracket
    1 - exp(-E0/(s V0)) (eq 8.9b), or 1 - exp{-[(s - 1/2)!/(2 (1/2)! s!)] (E0/V0)^(1/2)} (eq 8.9a) at E0/V0 <= 3.
    A rotor with V0 = 0 is free, and the term is X^(1/2) (eq 8.17)."""
    s = len(frequencies)
    kt = temperature / SECOND_RADIATION_CONSTANT_CM_K
    x = reduced_energy(frequencies, e0, temperature)
    v0 = rotor["barrier_kJ_per_mol"] * CM_PER_KJ_PER_MOL
    if v0 == 0:
        return x ** 0.5
    b = ROTATIONAL_CONSTANT_CM_AMU_A2 / rotor["reduced_moment_amu_A2"]
    n = rotor["symmetry_number"]
    if e0 / v0 <= LOW_BARRIER_RATIO:
        bracket = 1 - np.exp(-gamma(s + 0.5) / (2 * gamma(1.5) * gamma(s + 1)) * (e0 / v0) ** 0.5)
    else:
        bracket = 1 - np.exp(-e0 / (s * v0))
    partition = ((1 - np.exp(-kt / v0)) ** 1.2
                 + np.exp(-1.2 * kt / v0) / (np.sqrt(pi * kt / b) * (1 - np.exp(-n * np.sqrt(b * v0) / kt))))
    return x ** 0.5 * bracket / partition


def free_rotor_term(frequencies, e0, temperature):
    """Return the factor of one free rotor in eq 8.17 of Troe 1977 without the factorial ratio: X^(1/2)."""
    return reduced_energy(frequencies, e0, temperature) ** 0.5


def torsion_term(rotor, frequencies, e0, temperature):
    """Return the factor of one torsional oscillator in eq 8.18 of Troe 1977 without the factor 1/s:
    (E0 + a(E0) E_z) [1 - exp(-h nu_tors/kT)] / (h nu_tors), with nu_tors the frequency of the rotor mode."""
    kt = temperature / SECOND_RADIATION_CONSTANT_CM_K
    nu = rotor["frequency_cm"]
    return reduced_energy(frequencies, e0, temperature) * kt * (1 - np.exp(-nu / kt)) / nu


def internal_rotation_factor(rotors, frequencies, e0, temperature):
    """Return the upper limit of F_rot,int for the rotors of a molecule with the harmonic oscillators frequencies.

    Each rotor is a hindered rotor (eq 8.16, or eq 8.17 at V0 = 0) or a torsional oscillator (eq 8.18). The
    factorial ratio is (s - 1)!/(s - 1 + d)!, with d = 1/2 for each rotor and 1 for each torsional oscillator (Troe
    1977, text after eq 8.17). The function returns the largest value over these choices: for k torsional
    oscillators, the best choice takes the k rotors with the largest ratio of the torsion term to the rotor term."""
    s = len(frequencies)
    if not rotors:
        return 1.0
    rotor_terms = np.array([max(hindered_rotor_term(r, frequencies, e0, temperature),
                                free_rotor_term(frequencies, e0, temperature)) for r in rotors])
    torsion_terms = np.array([torsion_term(r, frequencies, e0, temperature) for r in rotors])
    order = np.argsort(-(torsion_terms / rotor_terms))
    best = 0.0
    for k in range(len(rotors) + 1):
        chosen = np.zeros(len(rotors), dtype=bool)
        chosen[order[:k]] = True
        product = np.prod(np.where(chosen, torsion_terms, rotor_terms))
        best = max(best, gamma(s) / gamma(s + (len(rotors) - k) / 2 + k) * product)
    return best


def threshold_energy(dissociation, constants):
    """Return E0 (cm-1) of a dissociation: the enthalpies of formation at 0 K of the products less that of the
    molecule."""
    formation = constants["enthalpy_of_formation_0K_kJ_per_mol"]
    products = dissociation["products"]
    e0_kj = sum(n * formation[p] for p, n in products.items()) - formation[dissociation["molecule"]]
    return e0_kj * CM_PER_KJ_PER_MOL


def ceiling_parts(dissociation, constants, temperatures):
    """Return, for each temperature and treatment (all oscillators; rotors), the parts of the strong-collision limit
    of ln(k0/Z_LJ): s, vibrational_part, F_anh, F_rot max, F_rot,int and ln_ceiling = ln(vibrational_part F_anh
    F_rot max F_rot,int). A molecule without internal rotors has only the first treatment."""
    import pandas as pd
    name = dissociation["molecule"]
    molecules = constants["molecules"]
    linear = geometry_of(name, molecules) == "linear"
    frequencies = list(frequencies_of(name, molecules))
    rotors = rotors_of(name, molecules)
    oscillators = list(frequencies)
    for rotor in rotors:
        oscillators.remove(rotor["frequency_cm"])
    e0 = threshold_energy(dissociation, constants)
    t = np.atleast_1d(np.asarray(temperatures, dtype=float))
    top = int(e0) + int(COUNT_SPAN_KT * t.max() / SECOND_RADIATION_CONSTANT_CM_K)
    treatments = [("all oscillators", frequencies, [])] + ([("rotors", oscillators, rotors)] if rotors else [])
    rows = []
    for label, modes, own_rotors in treatments:
        counts = harmonic_counts(tuple(modes), top)
        s = len(modes)
        for temperature in t:
            part = vibrational_part(counts, e0, temperature)[0]
            f_anh = anharmonicity_factor(s, s)
            f_rot = rotational_factor_max(modes, e0, temperature, linear)
            f_int = internal_rotation_factor(own_rotors, modes, e0, temperature)
            rows.append({"temperature_K": temperature, "treatment": label, "s": s, "vibrational_part": part,
                         "f_anh": f_anh, "f_rot_max": f_rot, "f_rot_int": f_int,
                         "ln_ceiling": np.log(part * f_anh * f_rot * f_int)})
    return pd.DataFrame(rows)


def ln_ceiling_over_collision_rate(dissociation, constants, temperatures):
    """Return the strong-collision upper limit of ln(k0 / Z_LJ) of a dissociation at each temperature: the larger
    value of ln(vibrational_part x F) over the treatments of ceiling_parts."""
    parts = ceiling_parts(dissociation, constants, temperatures)
    t = np.atleast_1d(np.asarray(temperatures, dtype=float))
    largest = parts.groupby("temperature_K").ln_ceiling.max()
    return largest.loc[t].to_numpy()
