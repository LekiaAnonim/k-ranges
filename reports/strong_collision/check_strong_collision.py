"""Checks of the strong-collision limit of minimal/strong_collision.py (law A4) for any molecule with the data.

The checks:
  1. The internal-rotation equations against Troe 1977, Table I: eq 8.16 (F_rot,int), eq 8.17 (free rotor) and
     eq 8.18 (torsional oscillator) for H2O2, HNO3 and C2H6, with Troe's own inputs (troe_1977_rotor_molecules.yaml).
  2. The limit is an upper limit: for the same three molecules, with Troe's inputs, the limit of ln(k0/Z_LJ) is not
     below Troe's own strong-collision value ln(k0^sc/Z_LJ) at any temperature of the table.
  3. The choice of torsional oscillators among r rotors (internal_rotation_factor) equals the largest value over all
     3^r choices of hindered rotor, free rotor and torsional oscillator for each rotor.
  4. A free rotor (V0 = 0) gives eq 8.17, and a linear molecule uses eq 15a.
  5. The module stops with a message for a diatomic molecule, for a rotor without its data, for elements that do not
     balance, for a wrong number of frequencies and for a rotor mode that is not a frequency of the molecule.
  6. For the dissociations of the run (data/molecular_constants.yaml), the limit with the rotor data against the
     limit of the module before the rotor equations: minimal/strong_collision.py and data/molecular_constants.yaml
     of git commit BEFORE_ROTORS.
  7. The geometry (atom, linear or nonlinear) that geometry_of finds from the frequencies agrees with the geometry
     index of the published transport files (data/transport_geometry.csv) and of the mechanisms of the run that have
     transport data; a flag linear and transport data that disagree are reported and do not change the geometry.

Run from k_ranges: python -m reports.strong_collision.check_strong_collision
"""
import copy
import itertools
import warnings
from math import gamma
from pathlib import Path

import numpy as np
import yaml

from minimal import strong_collision as sc

HERE = Path(__file__).resolve().parent
K_RANGES = HERE.parents[1]
TROE_ROTORS = HERE / "troe_1977_rotor_molecules.yaml"
CONSTANTS = K_RANGES / "data" / "molecular_constants.yaml"
BEFORE_ROTORS = "275da90"      # the last commit with the fixed factor 1.3 for a hindered rotor
CM_PER_KCAL = 4.184 * sc.CM_PER_KJ_PER_MOL
FACTOR_AGREEMENT = 0.15        # the largest relative difference from a factor of Troe's table that passes check 1


def troe_constants(name, entry):
    """Return a constants dict for one molecule of troe_1977_rotor_molecules.yaml, with E0 as Troe gives it."""
    rotor = entry["rotor"]
    products = entry["products"]
    e0_kj = entry["e0_kcal_per_mol"] * 4.184
    count = sum(products.values())
    return {"dissociations": [{"molecule": name, "products": products}],
            "enthalpy_of_formation_0K_kJ_per_mol": {name: 0.0, **{p: e0_kj / count for p in products}},
            "molecules": {name: {"linear": False, "frequencies_cm": entry["frequencies_cm"],
                                 "hindered_rotors": [{"frequency_cm": rotor["frequency_cm"],
                                                      "barrier_kJ_per_mol": rotor["barrier_kcal_per_mol"] * 4.184,
                                                      "symmetry_number": rotor["symmetry_number"],
                                                      "reduced_moment_amu_A2": rotor["reduced_moment_amu_A2"]}]}}}


def check_troe_table():
    """Checks 1 and 2. Return the rows of the comparison."""
    rows = []
    for name, entry in yaml.safe_load(TROE_ROTORS.read_text()).items():
        constants = troe_constants(name, entry)
        sc.check_constants(constants)
        dissociation = constants["dissociations"][0]
        rotor = constants["molecules"][name]["hindered_rotors"][0]
        oscillators = [f for f in entry["frequencies_cm"] if f != rotor["frequency_cm"]]
        e0 = entry["e0_kcal_per_mol"] * CM_PER_KCAL
        s = len(oscillators)
        temperatures = sorted(entry["temperatures"])
        ceiling = sc.ln_ceiling_over_collision_rate(dissociation, constants, temperatures)
        for t, limit in zip(temperatures, ceiling):
            troe = entry["temperatures"][t]
            ratio = gamma(s) / gamma(s + 0.5)
            mine = {"F_rot_int": ratio * sc.hindered_rotor_term(rotor, oscillators, e0, t),
                    "F_free": ratio * sc.free_rotor_term(oscillators, e0, t),
                    "F_tors": sc.torsion_term(rotor, oscillators, e0, t) / s}
            kt = t / sc.SECOND_RADIATION_CONSTANT_CM_K
            troe_ln = np.log(troe["k0_sc"] * np.exp(-e0 / kt) / troe["Z_over_Ar"])
            rows.append({"molecule": name, "temperature_K": t,
                         **{f"{key}_ratio": mine[key] / troe[key] for key in mine},
                         "limit_minus_troe_k0_sc": limit - troe_ln})
    return rows


def brute_force_internal_rotation(rotors, frequencies, e0, temperature):
    """Return the largest F_rot,int over all 3^r choices of hindered rotor, free rotor and torsional oscillator."""
    s = len(frequencies)
    options = []
    for rotor in rotors:
        options.append([(0.5, sc.hindered_rotor_term(rotor, frequencies, e0, temperature)),
                        (0.5, sc.free_rotor_term(frequencies, e0, temperature)),
                        (1.0, sc.torsion_term(rotor, frequencies, e0, temperature))])
    best = 0.0
    for choice in itertools.product(*options):
        d = sum(c[0] for c in choice)
        best = max(best, gamma(s) / gamma(s + d) * np.prod([c[1] for c in choice]))
    return best


def check_rotor_choice():
    """Check 3 with random rotors."""
    generator = np.random.default_rng(1)
    worst = 0.0
    for _ in range(50):
        frequencies = list(generator.uniform(400, 3500, size=12).round())
        rotors = [{"frequency_cm": float(generator.uniform(80, 400)), "barrier_kJ_per_mol": float(generator.uniform(0, 30)),
                   "symmetry_number": int(generator.integers(1, 4)),
                   "reduced_moment_amu_A2": float(generator.uniform(0.3, 5))} for _ in range(4)]
        e0, t = float(generator.uniform(15000, 40000)), float(generator.uniform(300, 3000))
        fast = sc.internal_rotation_factor(rotors, frequencies, e0, t)
        slow = brute_force_internal_rotation(rotors, frequencies, e0, t)
        worst = max(worst, abs(fast / slow - 1))
    return worst


def check_limits():
    """Check 4. Return the largest relative differences."""
    frequencies, e0, t = [3000.0, 1500.0, 1000.0, 800.0], 20000.0, 1500.0
    free = {"frequency_cm": 200.0, "barrier_kJ_per_mol": 0.0, "symmetry_number": 3, "reduced_moment_amu_A2": 1.6}
    free_difference = abs(sc.hindered_rotor_term(free, frequencies, e0, t) / sc.free_rotor_term(frequencies, e0, t) - 1)
    linear = sc.rotational_factor_max(frequencies, e0, t, linear=True)
    linear_difference = abs(linear / (sc.reduced_energy(frequencies, e0, t) / len(frequencies)) - 1)
    return free_difference, linear_difference


def check_errors():
    """Check 5. Return the messages; stop when a wrong file passes."""
    good = troe_constants("C2H6", yaml.safe_load(TROE_ROTORS.read_text())["C2H6"])
    wrong = {}
    case = copy.deepcopy(good)
    case["dissociations"] = [{"molecule": "O2", "products": {"O": 2}}]
    case["enthalpy_of_formation_0K_kJ_per_mol"].update({"O2": 0.0, "O": 246.8})
    case["molecules"]["O2"] = {"linear": True, "frequencies_cm": [1556]}
    wrong["diatomic"] = case
    case = copy.deepcopy(good)
    del case["molecules"]["C2H6"]["hindered_rotors"][0]["reduced_moment_amu_A2"]
    wrong["rotor without data"] = case
    case = copy.deepcopy(good)
    case["dissociations"][0]["products"] = {"CH3": 1}
    wrong["elements"] = case
    case = copy.deepcopy(good)
    case["molecules"]["C2H6"]["frequencies_cm"] = case["molecules"]["C2H6"]["frequencies_cm"][:-1]
    wrong["frequencies"] = case
    case = copy.deepcopy(good)
    case["molecules"]["C2H6"]["hindered_rotors"][0]["frequency_cm"] = 290
    wrong["rotor mode"] = case
    messages = {}
    for label, case in wrong.items():
        try:
            sc.check_constants(case)
        except ValueError as error:
            messages[label] = str(error)
        else:
            raise SystemExit(f"check 5: the case '{label}' passed")
    return messages


def check_geometry():
    """Check 7. Return the comparison with the published files, the comparison with each mechanism, and the messages
    for wrong data."""
    import cantera as ct
    constants = sc.constants_of(CONSTANTS)
    published = sc.check_transport_geometry(constants, sc.published_geometry(CONSTANTS.parent / "transport_geometry.csv"),
                                            "the published files")
    mechanisms = {}
    for path in sorted((K_RANGES / "results" / "thermo").glob("*.yaml")):
        gas = ct.Solution(str(path))
        geometry = {s.name.upper(): {s.transport.geometry: 1} for s in gas.species() if s.transport is not None}
        mechanisms[path.stem] = (sc.check_transport_geometry(constants, geometry, path.stem) if geometry
                                 else "no transport data")
    messages = {}
    case = copy.deepcopy(constants)
    case["molecules"]["H2O2"]["linear"] = True
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        sc.check_constants(case)
    if len(caught) != 1 or sc.geometry_of("H2O2", case["molecules"]) != "nonlinear":
        raise SystemExit("check 7: a wrong flag was not reported, or it changed the geometry")
    dissociation = next(d for d in case["dissociations"] if d["molecule"] == "H2O2")
    same = np.array_equal(sc.ln_ceiling_over_collision_rate(dissociation, case, [1000.0]),
                          sc.ln_ceiling_over_collision_rate(dissociation, constants, [1000.0]))
    if not same:
        raise SystemExit("check 7: a wrong flag changed the limit")
    messages["flag linear: true for H2O2 (reported, the limit is the same)"] = str(caught[0].message)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        rows = sc.check_transport_geometry(constants, {"H2O2": {"linear": 5, "nonlinear": 2}}, "a test table")
    if len(caught) != 1 or rows[0]["agrees"] or rows[0]["geometry_of"] != "nonlinear":
        raise SystemExit("check 7: a wrong transport geometry was not reported, or it changed the geometry")
    messages["transport data give H2O2 as linear (reported, the calculation uses nonlinear)"] = str(caught[0].message)
    return published, mechanisms, messages


def module_before_rotors():
    """Return the module minimal/strong_collision.py of commit BEFORE_ROTORS and the path of its constants file, in a
    temporary folder."""
    import importlib.util
    import subprocess
    import tempfile
    folder = Path(tempfile.mkdtemp())
    for name in ("minimal/strong_collision.py", "data/molecular_constants.yaml"):
        text = subprocess.run(["git", "show", f"{BEFORE_ROTORS}:{name}"], cwd=K_RANGES, capture_output=True,
                              text=True, check=True).stdout
        (folder / Path(name).name).write_text(text)
    spec = importlib.util.spec_from_file_location("strong_collision_before_rotors", folder / "strong_collision.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module, folder / "molecular_constants.yaml"


def compare_run_dissociations(temperatures=(1000.0, 2000.0, 3064.53)):
    """Check 6. Return, for each dissociation of the run, the new limit less the old one and the treatment that gives
    the new limit."""
    old_module, old_file = module_before_rotors()
    constants = sc.constants_of(CONSTANTS)
    old_constants = old_module.constants_of(old_file)
    rows = []
    for dissociation, old_dissociation in zip(constants["dissociations"], old_constants["dissociations"]):
        new = sc.ln_ceiling_over_collision_rate(dissociation, constants, temperatures)
        old = old_module.ln_ceiling_over_collision_rate(old_dissociation, old_constants, temperatures)
        parts = sc.ceiling_parts(dissociation, constants, temperatures)
        best = parts.loc[parts.groupby("temperature_K").ln_ceiling.idxmax()]
        for t, n, o, treatment in zip(temperatures, new, old, best.treatment):
            rows.append({"molecule": dissociation["molecule"], "temperature_K": t, "new_minus_old": n - o,
                         "treatment": treatment})
    return rows


def main():
    import pandas as pd
    pd.set_option("display.width", 200)
    table = pd.DataFrame(check_troe_table())
    print("1-2. Troe 1977, Table I: ratio of each factor to Troe's value; limit less Troe's ln(k0^sc/Z_LJ)")
    print(table.round(3).to_string(index=False))
    if (table.limit_minus_troe_k0_sc < 0).any():
        raise SystemExit("check 2: the limit is below Troe's strong-collision k0")
    print(f"\n3. internal_rotation_factor against all 3^r choices (50 random cases, r = 4): largest relative "
          f"difference {check_rotor_choice():.1e}")
    free, linear = check_limits()
    print(f"4. free rotor against eq 8.17: {free:.1e}; linear F_rot max against eq 15a: {linear:.1e}")
    print("5. the messages for wrong files:")
    for label, message in check_errors().items():
        print(f"   {label}: {message}")
    print("6. the dissociations of the run: new limit less old limit (ln k)")
    print(pd.DataFrame(compare_run_dissociations()).round(3).to_string(index=False))
    published, mechanisms, messages = check_geometry()
    print("7. the geometry from the frequencies against the transport data")
    print("   published transport files (number of files):")
    print(pd.DataFrame(published).to_string(index=False))
    for name, rows in mechanisms.items():
        print(f"   {name}:", rows if isinstance(rows, str) else
              "; ".join(f"{r['species']} {r['geometry_of']} = {r['most_sources']}" for r in rows))
    for label, message in messages.items():
        print(f"   {label}: {message}")


if __name__ == "__main__":
    main()
