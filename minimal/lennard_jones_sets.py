"""The published Lennard-Jones parameters of the species of the collision limits (laws A2 and A4 of priors.py).

The collision rate constant Z_LJ of the collision limits depends on the Lennard-Jones parameters (epsilon / k_B and
sigma) of the two species. Published mechanisms give different values for some species; for example, the transport
files that we hold give five different sets for H2O2. The priors file can name a table of these sets
(lennard_jones_sets); the collision limits then use, for each pair of species and each temperature, the largest Z_LJ
over all combinations of a published set of the first species and a published set of the second. Thus a limit does not
remove a point that the transport data of some published mechanism would allow.

This module makes the table. It reads every transport file of published mechanisms in a folder (the CHEMKIN transport
format: name, geometry index 0, 1 or 2, epsilon / k_B in K, sigma in angstrom, dipole moment, polarizability, rotational
relaxation number) and writes one row for each distinct (species, epsilon / k_B, sigma), with the number of files that
give it and one example file. Values are rounded to 0.1 K and 0.001 angstrom, so a copy of a set is one row. A file
gives no value for a species when it has two different entries for it. A line counts only when its geometry index is
0, 1 or 2, its epsilon / k_B is positive and its sigma is between 0 and LARGEST_DIAMETER angstrom; thus the lines of
pair-specific collision integrals (for example "H HE -9.66994 2.10026 ..." in Burke et al. 2012) are not read.

A row of EXCLUDED stays in the table with used = false and the evidence in the column note; the collision limits do not
use it. A row goes in EXCLUDED only when the evidence shows a misprint, not because its value is unusual.

Run (from k_ranges):  python -m minimal.lennard_jones_sets FOLDER [OUT_FILE]
  FOLDER is the folder of the published mechanisms; OUT_FILE is data/lennard_jones_sets.csv when it is not given.
"""
import collections
import sys
from pathlib import Path

import pandas as pd

SPECIES = ("H", "O", "H2", "O2", "OH", "H2O", "HO2", "H2O2", "N2", "AR", "HE")
PATTERNS = ("*tran*.dat", "*transport*.dat", "*trans*.dat", "*tran*.txt", "*transport*.txt", "*trans*.txt")
LARGEST_DIAMETER = 10.0           # angstrom; a larger value is a broken entry
OUT_FILE = Path(__file__).resolve().parents[1] / "data" / "lennard_jones_sets.csv"
# (species, epsilon / k_B, sigma): the evidence of a misprint.
EXCLUDED = {
    ("H", 1450.0, 2.05): "misprint of 145.0 K: MB-Dooley/mb_cnf_08_transport.dat prints 1450.000 with sigma 2.050; "
                         "the 256 files with sigma 2.050 give 145.0 K",
}


def entries_of(path):
    """Return {species: {(epsilon/k_B in K, sigma in angstrom)}} of the species of SPECIES in one transport file."""
    found = collections.defaultdict(set)
    for line in path.read_text(errors="ignore").splitlines():
        part = line.split("!")[0].split()
        if len(part) < 4 or part[0].upper() not in SPECIES or part[1] not in ("0", "1", "2"):
            continue
        try:
            epsilon, sigma = float(part[2]), float(part[3])
        except ValueError:
            continue
        if epsilon > 0 and 0 < sigma <= LARGEST_DIAMETER:
            found[part[0].upper()].add((round(epsilon, 1), round(sigma, 3)))
    return found


def collect(folder):
    """Return the table of the module docstring for the transport files in folder."""
    folder = Path(folder).resolve()
    paths = sorted({p for pattern in PATTERNS for p in folder.rglob(pattern)
                    if p.is_file() and "site-packages" not in p.parts})
    sets = collections.defaultdict(list)
    for path in paths:
        for species, values in entries_of(path).items():
            if len(values) == 1:
                sets[(species, *next(iter(values)))].append(path.relative_to(folder).as_posix())
    rows = [{"species": s, "epsilon_over_k_K": e, "sigma_angstrom": g, "files": len(v),
             "used": (s, e, g) not in EXCLUDED, "note": EXCLUDED.get((s, e, g), ""), "example": v[0]}
            for (s, e, g), v in sets.items()]
    table = pd.DataFrame(rows).sort_values(["species", "files"], ascending=[True, False], ignore_index=True)
    return table, len(paths)


def main():
    folder = sys.argv[1]
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else OUT_FILE
    table, count = collect(folder)
    table.to_csv(out, index=False)
    print(f"{count} transport files in {folder}; {len(table)} distinct (species, epsilon, sigma) rows ({out})")
    print(table.drop(columns=["example", "note"]).to_string(index=False))


if __name__ == "__main__":
    main()
