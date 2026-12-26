"""The uncertainty of the collision rate constant Z of OH + HO2 and OH + H2O2, from the published Lennard-Jones
parameters and from the choice of the collision model.

Part 1 (collect) reads the transport files of published mechanisms in a folder and writes transport_sets.csv: one row
for each distinct set of Lennard-Jones parameters of OH, HO2 and H2O2, with the parameters taken from the same file.
A file is left out when it has two different entries for one of these species, or a collision diameter above 10
angstrom (a broken file). The row gives the number of files with the set and one example file.

Part 2 (compute) reads transport_sets.csv and writes z_uncertainty.csv: for each set and each of three collision
models, k/Z of HO2 + OH -> H2O + O2 at the highest temperature of the simulations (law_scan.json) and k/Z of
OH + H2O2 -> H2O + HO2 at 2554 K, with k of GRI-Mech 3.0 (rates.py). The collision models are:
  - hard sphere: Z = N_A pi sigma_AB^2 sqrt(8 k_B T / (pi mu));
  - Lennard-Jones with Omega(2,2)*: the hard-sphere Z times Omega(2,2)*(T*), the form of the collision-limit law;
  - Lennard-Jones with Omega(1,1)*: the hard-sphere Z times Omega(1,1)*(T*).
The collision integrals are the fits of Neufeld, Janzen and Aziz, J. Chem. Phys. 57 (1972) 1100, with the constants of
their table I. sigma_AB and epsilon_AB use the combining rules of the law.

Run (from k_ranges, in the ratecamp environment):
    python -m reports.gri_oh_h2o2_collision_limit.z_uncertainty collect FOLDER    (once; FOLDER has the mechanisms)
    python -m reports.gri_oh_h2o2_collision_limit.z_uncertainty compute
"""
import collections
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from reports.gri_oh_h2o2_collision_limit import rates

HERE = Path(__file__).resolve().parent
SETS_FILE = HERE / "transport_sets.csv"
RESULT_FILE = HERE / "z_uncertainty.csv"
SPECIES = ("OH", "HO2", "H2O2")
PATTERNS = ("*tran*.dat", "*transport*.dat", "*trans*.dat", "*tran*.txt", "*transport*.txt", "*trans*.txt")
LARGEST_DIAMETER = 10.0           # angstrom; a larger value is a broken file
AVOGADRO = 6.02214076e23
BOLTZMANN = 1.380649e-23
H2O2_TEMPERATURE = 2554.0         # the highest anchor temperature, as in the rest of the report


def omega22(t_star):
    """Return Omega(2,2)*(T*) of Neufeld, Janzen and Aziz (1972)."""
    return (1.16145 * t_star ** -0.14874 + 0.52487 * np.exp(-0.77320 * t_star)
            + 2.16178 * np.exp(-2.43787 * t_star))


def omega11(t_star):
    """Return Omega(1,1)*(T*) of Neufeld, Janzen and Aziz (1972)."""
    return (1.06036 * t_star ** -0.15610 + 0.19300 * np.exp(-0.47635 * t_star)
            + 1.03587 * np.exp(-1.52996 * t_star) + 1.76474 * np.exp(-3.89411 * t_star))


MODELS = {"hard sphere": lambda t_star: 1.0, "Lennard-Jones, Omega(2,2)*": omega22,
          "Lennard-Jones, Omega(1,1)*": omega11}


def entries_of(path):
    """Return {species: {(epsilon/k_B in K, sigma in angstrom)}} of OH, HO2 and H2O2 in one transport file."""
    found = collections.defaultdict(set)
    for line in path.read_text(errors="ignore").splitlines():
        part = line.split("!")[0].split()
        if len(part) >= 4 and part[0].upper() in SPECIES:
            try:
                found[part[0].upper()].add((round(float(part[2]), 1), round(float(part[3]), 3)))
            except ValueError:
                continue
    return found


def collect(folder):
    """Part 1 of the module docstring."""
    folder = Path(folder).resolve()
    paths = sorted({p for pattern in PATTERNS for p in folder.rglob(pattern)
                    if p.is_file() and "site-packages" not in p.parts})
    sets = collections.defaultdict(list)
    for path in paths:
        found = entries_of(path)
        if any(len(values) > 1 for values in found.values()) or not all(found.get(s) for s in SPECIES):
            continue
        key = tuple(value for s in SPECIES for value in next(iter(found[s])))
        if max(key[1::2]) > LARGEST_DIAMETER:
            continue
        sets[key].append(path.relative_to(folder).as_posix())
    rows = [{"OH_epsilon_K": k[0], "OH_sigma_A": k[1], "HO2_epsilon_K": k[2], "HO2_sigma_A": k[3],
             "H2O2_epsilon_K": k[4], "H2O2_sigma_A": k[5], "files": len(v), "example": v[0]}
            for k, v in sorted(sets.items(), key=lambda item: -len(item[1]))]
    pd.DataFrame(rows).to_csv(SETS_FILE, index=False)
    print(f"{len(paths)} transport files in {folder}; {len(rows)} distinct sets ({SETS_FILE.name})")


def collision_rate(first, second, temperature, model):
    """Return Z (cm3/mol/s) of two species given as (epsilon/k_B in K, sigma in angstrom, molar mass in g/mol)."""
    sigma = 0.5 * (first[1] + second[1]) * 1e-10
    epsilon = np.sqrt(first[0] * second[0])
    reduced_mass = first[2] * second[2] / (first[2] + second[2]) / 1e3 / AVOGADRO
    speed = np.sqrt(8 * BOLTZMANN * temperature / (np.pi * reduced_mass))
    return AVOGADRO * np.pi * sigma ** 2 * speed * MODELS[model](temperature / epsilon) * 1e6


def compute():
    """Part 2 of the module docstring."""
    t_hi = json.loads((HERE / "law_scan.json").read_text())["t_hi"]
    k_ho2 = rates.term_values(rates.entries_of("GRI-Mech 3.0", rates.HO2_OH), [t_hi]).sum()
    k_h2o2 = rates.rate("GRI-Mech 3.0", [H2O2_TEMPERATURE])[0]
    rows = []
    for _, s in pd.read_csv(SETS_FILE).iterrows():
        oh = (s.OH_epsilon_K, s.OH_sigma_A, rates.MOLAR_MASS["OH"])
        ho2 = (s.HO2_epsilon_K, s.HO2_sigma_A, rates.MOLAR_MASS["HO2"])
        h2o2 = (s.H2O2_epsilon_K, s.H2O2_sigma_A, rates.MOLAR_MASS["H2O2"])
        for model in MODELS:
            rows.append({**s.to_dict(), "model": model, "t_hi": t_hi,
                         "ho2_oh_k_over_z": k_ho2 / collision_rate(oh, ho2, t_hi, model),
                         "oh_h2o2_k_over_z": k_h2o2 / collision_rate(oh, h2o2, H2O2_TEMPERATURE, model)})
    table = pd.DataFrame(rows)
    table.to_csv(RESULT_FILE, index=False, float_format="%.6g")
    print(table[["files", "model", "ho2_oh_k_over_z", "oh_h2o2_k_over_z"]].round(3).to_string(index=False))


if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] == "collect":
        collect(sys.argv[2])
    elif len(sys.argv) >= 2 and sys.argv[1] == "compute":
        compute()
    else:
        raise SystemExit("usage: python -m reports.gri_oh_h2o2_collision_limit.z_uncertainty collect FOLDER | compute")
