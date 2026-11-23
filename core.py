import json
from collections import Counter
from pathlib import Path

import cantera as ct
import pandas as pd
import yaml

from mechanisms import MECHANISMS, source_file, species_ids

HERE = Path(__file__).resolve().parent
BATH_GASES = {"Ar", "He", "N2"}
MEASUREMENTS = HERE / "results" / "measurements.csv"
OUT = HERE / "results" / "core"


def formula(species):
    """Return the formula of a species from its composition."""
    text = "".join(f"{e}{int(n) if n > 1 else ''}" for e, n in sorted(species.composition.items()) if n)
    return "OH" if text == "HO" else text


def mixture_species(measurements):
    """Return the formulas of the species of all measured mixtures."""
    return set().union(*(json.loads(m) for m in measurements["mixture"]))


def elements_of(species, formulas):
    """Return the elements of the species whose formulas are in formulas."""
    return set().union(*(s.composition for s in species if formula(s) in formulas))


def model(name, keep):
    """Return a mechanism with only the species that keep() accepts and the reactions among them."""
    path = source_file(name)
    names = [s.name for s in ct.Species.list_from_file(str(path)) if keep(s)]
    phase = {"name": "gas", "thermo": "ideal-gas", "species": [{f"{path}/species": names}], "kinetics": "gas",
             "reactions": [{f"{path}/reactions": "declared-species"}], "skip-undeclared-third-bodies": True}
    return ct.Solution(yaml=yaml.safe_dump({"phases": [phase]}))


def core_model(name, mixtures):
    """Return the measurement core of a mechanism for the measured mixtures."""
    reactive = elements_of(ct.Species.list_from_file(str(source_file(name))), mixtures - BATH_GASES)
    return model(name, lambda s: set(s.composition) <= reactive or formula(s) in mixtures & BATH_GASES)


def core_file(name):
    """Return the path of the core file of a mechanism."""
    return OUT / f"{name.replace(' ', '_')}.yaml"


def sides(reaction, label):
    """Return the reactants and the products of a reaction as sorted labels, without the third body."""
    return [tuple(sorted(Counter({label(n): int(v) for n, v in part.items()}).elements())) for part in (reaction.reactants, reaction.products)]


def keys(cores):
    """Return the key and the direction (+1 or -1) of each core reaction of each mechanism."""
    first, found = {}, {}
    for name, gas in cores.items():
        ids = species_ids(name)
        for i, r in enumerate(gas.reactions()):
            left, right = sides(r, ids.__getitem__)
            a, b = sides(r, lambda n: formula(gas.species(n)))
            key, forward = first.setdefault(frozenset([left, right]), (f"{' + '.join(a)} <=> {' + '.join(b)}", left))
            found[(name, i)] = (key, 1 if left == forward else -1)
    return found


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    mixtures = mixture_species(pd.read_csv(MEASUREMENTS))
    print('Experimental mixture: ', mixtures)
    cores = {}
    for name in MECHANISMS:
        cores[name] = core_model(name, mixtures)
        for i, r in enumerate(cores[name].reactions()):
            print(i, r.equation, r.rate.input_data)
        cores[name].write_yaml(str(core_file(name)), skip_user_defined=True)
        print(f"{name}: full {len(ct.Species.list_from_file(str(source_file(name))))} species -> core {cores[name].n_species} species, "
              f"{cores[name].n_reactions} reactions", flush=True)
    found = keys(cores)
    table = pd.DataFrame([{"mechanism": name, "core index": i, "equation": r.equation, "key": found[(name, i)][0], "direction": found[(name, i)][1]}
                          for name, gas in cores.items() for i, r in enumerate(gas.reactions())])
    print('Mechanism core', table)

if __name__ == "__main__":
    main()
