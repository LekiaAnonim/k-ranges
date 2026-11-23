"""Step 3 puts the ATcT enthalpy of formation into the core of each mechanism.

Each reactive species of a core (results/core/<mechanism>.yaml) gets the enthalpy of formation at 298.15 K of its
record in the live ATcT API. ATCT_IDS gives the ATcT ID of each formula, and the formula of the InChI of the record
must agree with the composition of the species. The enthalpy of the species moves by one constant: ΔH/R is added to
the a6 coefficient of both NASA-7 temperature ranges. Thus H(298.15 K) becomes the ATcT value, and S and Cp do not
change, because a6 is only in H. The bath gases keep the values of their mechanism. The rates do not change; the
reverse rates follow the new enthalpies. OH* (step 5) must move with OH, by the shift of OH in changes.csv.
Run core.py first. This step writes results/thermo/atct.csv, results/thermo/<mechanism>.yaml and
results/thermo/changes.csv.
usage: python thermo.py
"""
import json
import re
import subprocess
from urllib.parse import quote

import cantera as ct
import pandas as pd
import yaml

import core
from mechanisms import MECHANISMS

OUT = core.HERE / "results" / "thermo"
REFERENCE_TEMPERATURE = 298.15
ATCT_API = "https://atct.anl.gov/api/v1/species/get/by-atctid/?atctid="
ATCT_IDS = {"H": "12385-13-6*0", "H2": "1333-74-0*0", "O": "17778-80-2*0", "O2": "7782-44-7*0", "OH": "3352-57-6*0",
            "H2O": "7732-18-5*0", "HO2": "3170-83-0*0", "H2O2": "7722-84-1*0", "O3": "10028-15-6*0"}


def atct_record(atct_id):
    """Return one species record of the ATcT API, and its URL. The request uses curl, because the API refuses the
    Python urllib client (HTTP 403), and a request with a custom client name gets a Cloudflare challenge page instead
    of JSON."""
    url = ATCT_API + quote(atct_id)
    reply = subprocess.run(["curl", "-sf", url], capture_output=True, text=True, timeout=120)
    try:
        return json.loads(reply.stdout), url
    except json.JSONDecodeError:
        raise RuntimeError(f"{url}: no JSON reply (curl exit code {reply.returncode})") from None


def inchi_elements(inchi):
    """Return the number of atoms of each element in the formula layer of an InChI."""
    return {element: int(count or 1) for element, count in re.findall(r"([A-Z][a-z]?)(\d*)", inchi.split("/")[1])}


def atct_table():
    """Return the ATcT enthalpy of formation at 298.15 K of each reactive core species, by formula."""
    rows = {}
    for name in MECHANISMS:
        for species in ct.Solution(str(core.core_file(name))).species():
            formula = core.formula(species)
            if formula in core.BATH_GASES or formula in rows:
                continue
            if formula not in ATCT_IDS:
                raise ValueError(f"{name} {species.name}: no ATcT ID for {formula} in ATCT_IDS")
            record, url = atct_record(ATCT_IDS[formula])
            if inchi_elements(record["InChI"]) != {e: int(n) for e, n in species.composition.items() if n}:
                raise ValueError(f"{formula}: the ATcT record {record['ATcT_ID']} is {record['InChI']}")
            uncertainty = record["∆fH_298K_uncertainty"]
            rows[formula] = {"formula": formula, "label": record["Name"], "atct_id": record["ATcT_ID"],
                             "version": record["ATcT_TN_Version"], "dfH_298_kJ_per_mol": float(record["∆fH_298K"]),
                             "uncertainty_kJ_per_mol": 0.0 if uncertainty == "exact" else float(uncertainty), "source_url": url}
    return pd.DataFrame(sorted(rows.values(), key=lambda r: r["formula"])).set_index("formula")


def with_atct(name, atct):
    """Return the core file of a mechanism with the ATcT enthalpies, and the change of each species."""
    text = yaml.safe_load(core.core_file(name).read_text())
    gas, changes = ct.Solution(str(core.core_file(name))), []
    for entry in text["species"]:
        species = gas.species(str(entry["name"]))
        formula, own = core.formula(species), species.thermo.h(REFERENCE_TEMPERATURE) / 1e6 # "own" is the mechanism's own thermo
        used, source = own, "own value (bath gas)" if formula in core.BATH_GASES else "own value (no ATcT record)"
        if formula in atct.index:
            if entry["thermo"]["model"] != "NASA7":
                raise ValueError(f"{name} {species.name}: thermo model {entry['thermo']['model']}, not NASA7")
            used = float(atct.at[formula, "dfH_298_kJ_per_mol"])
            source = f"ATcT {atct.at[formula, 'version']} ({atct.at[formula, 'atct_id']})"
            for coefficients in entry["thermo"]["data"]:
                coefficients[5] += (used - own) * 1e6 / ct.gas_constant
        changes.append({"mechanism": name, "species": species.name, "formula": formula, "own_dfH_kJ_per_mol": own,
                        "used_dfH_kJ_per_mol": used, "shift_kJ_per_mol": used - own, "source": source})
    return text, changes


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    atct = atct_table()
    atct.to_csv(OUT / "atct.csv")
    print(atct[["atct_id", "version", "dfH_298_kJ_per_mol", "uncertainty_kJ_per_mol"]].to_string(), "\n")
    changes = []
    for name in MECHANISMS:
        text, rows = with_atct(name, atct)
        (OUT / core.core_file(name).name).write_text(yaml.safe_dump(text, sort_keys=False, default_flow_style=None, width=120))
        changes += rows
    changes = pd.DataFrame(changes)
    changes.to_csv(OUT / "changes.csv", index=False)
    print(changes.pivot(index="formula", columns="mechanism", values="shift_kJ_per_mol").round(3).to_string())


if __name__ == "__main__":
    main()
