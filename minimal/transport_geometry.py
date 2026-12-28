"""The geometry (atom, linear or nonlinear) that published transport files give for the molecules of a constants file.

A CHEMKIN transport file gives for each species a geometry index: 0 for an atom, 1 for a linear molecule and 2 for a
nonlinear molecule (name, geometry index, epsilon / k_B in K, sigma in angstrom, dipole moment, polarizability,
rotational relaxation number). strong_collision.py finds the geometry of a molecule from its number of atoms and its
number of frequencies, and checks it against this table.

This module reads every transport file of published mechanisms in a folder, with the same file names and the same line
rules as lennard_jones_sets.py, and writes one row for each (species, geometry) with the number of files that give it
and one example file. It reads only the species of the constants file (the keys of its molecules), compared in capital
letters. A file gives no geometry for a species when it has two different entries for it.

Run (from k_ranges):  python -m minimal.transport_geometry FOLDER [CONSTANTS_FILE [OUT_FILE]]
  FOLDER is the folder of the published mechanisms; CONSTANTS_FILE is data/molecular_constants.yaml and OUT_FILE is
  data/transport_geometry.csv when they are not given.
"""
import collections
import sys
from pathlib import Path

import pandas as pd
import yaml

from minimal.lennard_jones_sets import LARGEST_DIAMETER, PATTERNS

DATA = Path(__file__).resolve().parents[1] / "data"
CONSTANTS_FILE = DATA / "molecular_constants.yaml"
OUT_FILE = DATA / "transport_geometry.csv"
GEOMETRY_OF_INDEX = {"0": "atom", "1": "linear", "2": "nonlinear"}


def geometries_of(path, species):
    """Return {species: geometry} of one transport file for the species (capital letters) that it gives once."""
    found = collections.defaultdict(set)
    for line in path.read_text(errors="ignore").splitlines():
        part = line.split("!")[0].split()
        if len(part) < 4 or part[0].upper() not in species or part[1] not in GEOMETRY_OF_INDEX:
            continue
        try:
            epsilon, sigma = float(part[2]), float(part[3])
        except ValueError:
            continue
        if epsilon > 0 and 0 < sigma <= LARGEST_DIAMETER:
            found[part[0].upper()].add(GEOMETRY_OF_INDEX[part[1]])
    return {name: next(iter(values)) for name, values in found.items() if len(values) == 1}


def collect(folder, species):
    """Return the table of the module docstring for the transport files in folder and the species (capital
    letters), and the number of files read."""
    folder = Path(folder).resolve()
    paths = sorted({p for pattern in PATTERNS for p in folder.rglob(pattern)
                    if p.is_file() and "site-packages" not in p.parts})
    files = collections.defaultdict(list)
    for path in paths:
        for name, geometry in geometries_of(path, species).items():
            files[(name, geometry)].append(path.relative_to(folder).as_posix())
    rows = [{"species": name, "geometry": geometry, "files": len(found), "example": found[0]}
            for (name, geometry), found in files.items()]
    table = pd.DataFrame(rows, columns=["species", "geometry", "files", "example"])
    return table.sort_values(["species", "files"], ascending=[True, False], ignore_index=True), len(paths)


def main():
    folder = sys.argv[1]
    constants_file = Path(sys.argv[2]) if len(sys.argv) > 2 else CONSTANTS_FILE
    out_file = Path(sys.argv[3]) if len(sys.argv) > 3 else OUT_FILE
    molecules = yaml.safe_load(constants_file.read_text()).get("molecules") or {}
    table, count = collect(folder, {name.upper() for name in molecules})
    table.to_csv(out_file, index=False)
    print(f"{count} transport files; {len(table)} rows written to {out_file}")
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
