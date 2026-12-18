"""The studies of the rate network: direct measurements and theory calculations of k, as blocks.

A study gives values of k of one reaction at some temperatures. The rate network (rate_network.py) uses them to set
the allowed range of the anchors of step 4. This module reads the studies, converts them and makes the blocks.

The studies come from two places:
- the ReSpecTh files of direct rate constants (the folder respecth_folder of the job): k*.xml are experiments and
  t*.xml are theory. A file is used when its reaction is a key of results/core/reactions.csv and its value is k (no
  third body) or a low-pressure limit k0 ("LP" in the reaction name). A file with k at its own pressure ("(+M)" or
  "+ M") needs the fall-off form, thus it is listed as skipped.
- the input file of the network (rate_network_file of the job), which we write by hand. It has the rules for the
  uncertainty, the changes to the ReSpecTh studies and the studies that ReSpecTh does not have.

Each value becomes ln k in the direction of the key, in cm, mol and s. A value of the reverse reaction becomes
ln k_reverse + ln Kc, with the mean ln Kc of the mechanisms that have the key (ATcT enthalpies in each core). The units
"molecule" become "mol" with the Avogadro constant.

The input file can change a ReSpecTh study (by its file name, for example k00000018): weight 0 leaves the study out,
as a blocked entry of ATcT; leave_out_K leaves out the values at these temperatures (an entry error); u_sys or
barrier_kcal sets the systematic uncertainty; screen: false turns the screen off; note gives the reason.

The screen: a value that is more than SCREEN_LIMIT from the published ln k of every mechanism is a suspected entry
error. It stays out of the network, and the study lists it. The input file can turn the screen off for one study.
The window: a value outside WINDOW_K does not go into the network, because the three-term form of the network must
hold only near the anchors. WINDOW_K is the anchor span widened by half an anchor step in 1/T on each side.

One block is all values of one source (its DOI or its name) for one key, one kind and one bath gas. Two ReSpecTh files
of the same paper are thus one block. The values of a block share one systematic error, thus a block of 100 values
does not count as 100 independent values. The covariance of a block in ln k is
    C = diag(sigma_point^2) + s s^T,   s_i = u_sys(T_i) / 2,
with u_sys the 95 % half-width of the systematic error. For an experiment, sigma_point is the scatter of the
block about its own Arrhenius fit (a fit with three terms for 6 values or more, two terms for 4 or 5), or the reported
+- of the value (taken as one standard deviation) when it is larger, and never smaller than POINT_FLOOR. A theory value
has no scatter, thus its sigma_point is POINT_FLOOR, and its error is the systematic error of its method.
u_sys comes from, in this order: the input file (for the study), the ELTE "evaluated standard deviation" of the
ReSpecTh file (u_sys = 2 sigma), the rule of the input file. For theory, the rule is a barrier uncertainty dE, which
gives u_sys(T) = dE / (R T).
"""
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import yaml

AVOGADRO = 6.02214076e23
R_KCAL = 1.987204259e-3                   # kcal/mol/K
SCREEN_LIMIT = np.log(10.0)               # in ln k
POINT_FLOOR = 0.02                        # the smallest standard deviation of one value, in ln k


@dataclass
class Block:
    """The values of one source for one key, kind and bath gas, with their covariance (module docstring)."""
    source: str
    key: str
    kind: str                     # 'ln k' or 'ln k0(<collider>)'
    study_class: str              # 'experiment' or 'theory'
    files: list
    method: str
    temperature: np.ndarray       # K
    ln_k: np.ndarray              # in the direction of the key, cm mol s
    point_sigma: np.ndarray       # sigma_point of each value
    systematic: np.ndarray        # s = u_sys(T) / 2 of each value
    u_sys_from: str
    left_out: list = field(default_factory=list)      # (file, T, reason) of the values that the block does not use

    def covariance(self):
        """Return C = diag(sigma_point^2) + s s^T."""
        return np.diag(self.point_sigma ** 2) + np.outer(self.systematic, self.systematic)


# --- the reaction and the units ---------------------------------------------------------------------------------------

def side_species(text):
    """Return the sorted species of one side of a reaction; '2OH' counts as OH + OH, and M is not a species."""
    species = []
    for part in text.split("+"):
        part = part.strip()
        if part in ("", "M", "(", ")"):
            continue
        count = re.fullmatch(r"(\d+)\s*([A-Za-z].*)", part)
        species += [count.group(2).strip()] * int(count.group(1)) if count else [part]
    return tuple(sorted(s.upper() for s in species))


def written_form(reaction):
    """Return (left species, right species, term) of a reaction as a study writes it. term is 'k0' for a
    low-pressure limit (name starts with LP), 'k at pressure' for '(+M)' or '+ M', and 'k' otherwise."""
    text = reaction.strip()
    term = "k"
    if text.upper().startswith("LP"):
        term, text = "k0", text[2:]
    elif re.search(r"\(\s*\+\s*M\s*\)|\+\s*M\b", text):
        term = "k at pressure"
    text = re.sub(r"\(\s*\+\s*M\s*\)", "", text)
    left, right = re.split(r"<=>|=>|=", text)[0], re.split(r"<=>|=>|=", text)[-1]
    return side_species(left), side_species(right), term


def key_and_direction(reaction, keys):
    """Return (key, direction, term) of a reaction as written: direction 1 when it is written as the key and -1 when
    it is written in reverse. key is None when the reaction is not a key."""
    left, right, term = written_form(reaction)
    for key in keys:
        key_left, key_right = (side_species(s) for s in key.split(" <=> "))
        if (left, right) == (key_left, key_right):
            return key, 1, term
        if (left, right) == (key_right, key_left):
            return key, -1, term
    return None, None, term


def ln_unit_factor(units):
    """Return the order of k and the ln of the factor that converts k in these units to cm, mol and s. The units
    'cm3 molecule-1 s-1', 'mol-1 cm3 s-1', 'cm3/mol/s', 'cm6 molecule-2 s-1' and 's-1' are examples."""
    text = units.replace("_", " ").replace("moecule", "molecule")
    order = 1 + text.count("cm3") + 2 * text.count("cm6")
    if order == 1 and "s" not in text:
        raise ValueError(f"units {units}: not a rate constant")
    factor = (order - 1) * np.log(AVOGADRO) if "molecule" in text else 0.0
    return order, factor


# --- the ReSpecTh files ----------------------------------------------------------------------------------------------

def respecth_file(path, keys):
    """Return one study of a ReSpecTh file as a dictionary, or (None, reason) when the network cannot use it."""
    root = ET.parse(path).getroot()
    reaction = root.find("reaction")
    key, direction, term = key_and_direction(reaction.get("preferredKey"), keys)
    if key is None:
        return None, "not a key of the cores"
    if term == "k at pressure":
        return None, "k at the pressure of the measurement (needs the fall-off form)"
    common = {p.get("name"): p for p in root.findall("commonProperties/property")}
    evaluated = common.get("evaluated standard deviation")
    temperature, value, reported, units = [], [], [], None
    for group in root.findall("dataGroup"):
        properties = {p.get("id"): p for p in group.findall("property")}
        for point in group.findall("dataPoint"):
            row = {properties[c.tag].get("name"): (float(c.text), properties[c.tag]) for c in point
                   if c.tag in properties}
            if "temperature" not in row or "rate coefficient" not in row:
                continue
            k, k_property = row["rate coefficient"]
            units = units or k_property.get("units")
            if k_property.get("units") != units:
                raise ValueError(f"{path.name}: two units of k in one file")
            plus_minus = [(v, p) for v, p in row.values() if p.get("label", "").startswith("d_k")]
            relative = np.nan
            if plus_minus:
                d, p = plus_minus[0]
                relative = d if p.get("kind") == "relative" else d / k
            temperature.append(row["temperature"][0])
            value.append(k)
            reported.append(relative)
    doi = (root.findtext("bibliographyLink/referenceDOI") or "").strip()
    # a source is its DOI; a file without a real DOI (one file gives "wrongdoi") is known by its reference text
    source = doi if doi.startswith("10.") else (root.findtext("bibliographyLink/description") or path.stem).strip()
    return {"file": path.stem, "source": source, "reaction": reaction.get("preferredKey"), "key": key,
            "direction": direction, "term": term, "bath": (reaction.get("bulkgas") or "").upper(),
            "class": "theory" if path.stem.startswith("t") else "experiment",
            "method": (root.findtext("method") or "").strip(), "units": units,
            "temperature": np.array(temperature), "k": np.array(value), "reported": np.array(reported),
            "evaluated_sigma": float(evaluated.findtext("value")) if evaluated is not None else None}, None


def respecth_studies(folder, keys):
    """Return the studies of all ReSpecTh files in folder on a key, and the skipped files on a key with the reason."""
    studies, skipped = [], []
    for path in sorted(Path(folder).glob("[kt]*.xml")):
        study, reason = respecth_file(path, keys)
        if study is not None:
            studies.append(study)
        elif reason != "not a key of the cores":
            skipped.append((path.stem, reason))
    return studies, skipped


# --- the input file ----------------------------------------------------------------------------------------------------

def input_file(path, keys):
    """Return the rules, the changes to ReSpecTh studies (by file name) and the hand-written studies of the input
    file. A hand-written study gives: id, source, class, method, reaction (as written), units, bath (for a
    low-pressure limit), points [[T, k], ...] and, if known, u_sys (95 %, in ln k) or barrier_kcal (theory), weight
    and note."""
    given = yaml.safe_load(Path(path).read_text()) or {}
    rules = given["rules"]
    changes = given.get("respecth") or {}
    studies = []
    for entry in given.get("studies") or []:
        key, direction, term = key_and_direction(entry["reaction"], keys)
        if key is None or term == "k at pressure":
            raise ValueError(f"{path}: study {entry['id']}: the reaction {entry['reaction']} is not a key with k or k0")
        points = np.array(entry["points"], dtype=float)
        studies.append({"file": entry["id"], "source": entry["source"], "reaction": entry["reaction"], "key": key,
                        "direction": direction, "term": term, "bath": str(entry.get("bath", "")).upper(),
                        "class": entry["class"], "method": entry.get("method", ""), "units": entry["units"],
                        "temperature": points[:, 0], "k": points[:, 1], "reported": np.full(len(points), np.nan),
                        "evaluated_sigma": None, "u_sys": entry.get("u_sys"),
                        "barrier_kcal": entry.get("barrier_kcal"), "weight": entry.get("weight", 1.0),
                        "note": entry.get("note", "")})
    return rules, changes, studies


# --- the blocks ------------------------------------------------------------------------------------------------------

def kind_of(study, colliders):
    """Return the kind of the network rate of a study: 'ln k' or 'ln k0(<bath gas>)'. The bath gas takes the name of
    the collider of step 4 with the same formula (Ar for AR), and the first collider (the reference) when the study
    gives none."""
    if study["term"] == "k":
        return "ln k"
    bath = study["bath"] or colliders[0]
    return f"ln k0({next((c for c in colliders if c.upper() == bath.upper()), bath)})"


def own_scatter(temperature, ln_k):
    """Return the standard deviation of ln k about the Arrhenius fit of the block itself: three terms for 6 values or
    more, two terms (n = 0) for 4 or 5, and nan for fewer."""
    count = len(temperature)
    if count < 4:
        return np.nan
    columns = [np.ones(count), -1000 / temperature] + ([np.log(temperature)] if count >= 6 else [])
    basis = np.column_stack(columns)
    residual = ln_k - basis @ np.linalg.lstsq(basis, ln_k, rcond=None)[0]
    return float(np.sqrt(residual @ residual / (count - basis.shape[1])))


def make_blocks(studies, changes, rules, colliders, ln_k_in_key, published, window_k):
    """Return the blocks of all studies and the list of the values that stay out (screen and window).

    ln_k_in_key(key, direction, T, ln k as written) gives ln k in the direction of the key. published(key, kind, T)
    gives the published ln k of each mechanism that has the rate. colliders are the reference collider and the
    other colliders of step 4 (an array, one row per mechanism, and no row when no
    mechanism has it). A study with weight 0 in the input file stays out, as a blocked entry of ATcT does."""
    grouped = {}
    for study in studies:
        change = changes.get(study["file"], {})
        kind = kind_of(study, colliders)
        order, factor = ln_unit_factor(study["units"])
        ln_k = ln_k_in_key(study["key"], study["direction"], study["temperature"], np.log(study["k"]) + factor)
        own = published(study["key"], kind, study["temperature"])
        keep = np.ones(len(ln_k), dtype=bool)
        reasons = []
        if float(change.get("weight", study.get("weight", 1.0))) == 0:
            reasons += [(study["file"], t, "blocked in the input file (weight 0)") for t in study["temperature"]]
            keep[:] = False
        named = np.isin(study["temperature"], np.asarray(change.get("leave_out_K", []), dtype=float)) & keep
        reasons += [(study["file"], t, f"left out in the input file: {change.get('note', '')}")
                    for t in study["temperature"][named]]
        keep &= ~named
        if not len(own):
            reasons += [(study["file"], t, f"no mechanism has the rate {kind} of this key")
                        for t in study["temperature"][keep]]
            keep[:] = False
        if change.get("screen", True) and len(own):
            suspect = keep & np.all(np.abs(ln_k[None, :] - own) > SCREEN_LIMIT, axis=0)
            keep &= ~suspect
            reasons += [(study["file"], t, "screen: more than ln 10 from every mechanism")
                        for t in study["temperature"][suspect]]
        outside = (study["temperature"] < window_k[0]) | (study["temperature"] > window_k[1])
        reasons += [(study["file"], t, "outside the window") for t in study["temperature"][outside & keep]]
        keep &= ~outside
        block_id = (study["source"], study["key"], kind)
        entry = grouped.setdefault(block_id, {"studies": [], "left_out": []})
        entry["studies"].append((study, change, ln_k[keep], study["temperature"][keep], study["reported"][keep]))
        entry["left_out"] += reasons

    blocks = []
    for (source, key, kind), entry in grouped.items():
        parts = entry["studies"]
        temperature = np.concatenate([p[3] for p in parts])
        ln_k = np.concatenate([p[2] for p in parts])
        reported = np.concatenate([p[4] for p in parts])
        first = parts[0][0]
        change = {k: v for p in parts for k, v in p[1].items()}       # the changes of all files of the block
        files = [p[0]["file"] for p in parts]
        if not len(temperature):
            blocks.append(Block(source, key, kind, first["class"], files, first["method"], temperature, ln_k,
                                np.empty(0), np.empty(0), "no value to use", entry["left_out"]))
            continue
        # a theory value has no scatter: its error is the systematic error of its method
        scatter = own_scatter(temperature, ln_k) if first["class"] == "experiment" else np.nan
        point_sigma = np.fmax(np.fmax(np.nan_to_num(scatter, nan=0.0), np.nan_to_num(reported, nan=0.0)),
                              POINT_FLOOR)
        u_sys, u_from = systematic_u(first, change, rules, temperature)
        blocks.append(Block(source, key, kind, first["class"], files, first["method"], temperature, ln_k,
                            point_sigma, u_sys / 2, u_from, entry["left_out"]))
    return blocks


def systematic_u(study, change, rules, temperature):
    """Return u_sys (95 %, in ln k) at each temperature of a block, and where it comes from (module docstring)."""
    barrier = change.get("barrier_kcal", study.get("barrier_kcal"))
    if change.get("u_sys") is not None or study.get("u_sys") is not None:
        u = float(change.get("u_sys", study.get("u_sys")))
        return np.full(len(temperature), u), f"the input file: {change.get('u_from', 'u_sys of the study')}"
    if barrier is not None:
        return float(barrier) / (R_KCAL * temperature), f"the input file: barrier uncertainty {barrier} kcal/mol"
    if study.get("evaluated_sigma") is not None:
        return np.full(len(temperature), 2 * study["evaluated_sigma"]), "ReSpecTh evaluated standard deviation x 2"
    if study["class"] == "theory":
        barrier = float(rules["theory_barrier_kcal"])
        return barrier / (R_KCAL * temperature), f"rule: barrier uncertainty {barrier} kcal/mol"
    return np.full(len(temperature), float(rules["experiment_u_sys"])), "rule: experiment_u_sys"
