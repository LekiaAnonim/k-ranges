"""Step 4 makes the parameters, their allowed ranges and the published values of each mechanism.

A parameter is one number that sets the rate of one reaction key (results/core/reactions.csv) in every mechanism.
There are five kinds of parameter. The name of the kind is the number that the table stores:
- ln k is the rate constant of a reaction without a third body (the sum of its duplicates), at each anchor
  temperature.
- ln k0(R) is the low-pressure limit with the reference collider R as the third body, at each anchor.
- ln k_inf is the high-pressure limit of a fall-off reaction, at each anchor.
- F_cent is the centre of the Troe fall-off shape, at each anchor.
- ln k0(X)/k0(R) is one number for each other collider X, at the middle of the anchors in 1/T.
The units column gives the units of k inside the logarithm, for example "ln of cm3/mol/s".
The reference collider R is the diluent with the largest summed mole fraction over all measurements, and the other
colliders X are the other species of the measured mixtures. Nothing about the chemical system is fixed in this code.
ln k is in the direction of the key, in cm, mol and s. A reaction written in reverse gives k / Kc, with the ATcT
enthalpies of step 3. The anchors are ANCHOR_COUNT temperatures at equal steps in 1/T over the measured temperatures.
At a point of the parameters, ln k at every temperature is the published ln k plus one Arrhenius-form change,
d_alpha + d_n ln T - d_eps / T, through (parameter - published value) at the three anchors (ln_k_offset). Thus each
mechanism keeps the shape of its own k(T), and Cantera can apply the change to A, n and Ea of every reaction of the rate.

The allowed range of a parameter is the same in every mechanism. It is the union of two ranges:
- Our rule goes from the lowest published value - ln ALLOWED_FACTOR to the highest + ln ALLOWED_FACTOR (for F_cent,
  -+ FCENT_MARGIN, inside FCENT_LIMITS). Our rule is not an evaluated uncertainty.
- The Nagy range is ln k_mean -+ f(T) ln 10, for the k and k_inf that Nagy et al. 2015 evaluate (priors/nagy2015.py),
  at the anchors inside their temperature range. Their k0 are for N2, not for R, so we do not use them.
Thus every published value is inside its allowed range, and no anchor is narrower than the evaluated range. The Nagy
range stays in its own columns for the report. A rate whose published k0 is zero has no parameter; it is listed in
results/parameters/zero_rates.csv.

Run thermo.py first. This step writes results/parameters/parameters.csv and results/parameters/zero_rates.csv.
run (from k_ranges): python -m minimal.run JOB_FILE, with from_step: 4 and to_step: 4 in the job file
"""
import json
from functools import lru_cache

import cantera as ct
import numpy as np
import pandas as pd

from minimal import core
from minimal import thermo
from minimal import nagy2015
from minimal import job
from minimal import rate_network
from minimal import rate_studies

OUT = core.RESULTS / "parameters"
ANCHOR_COUNT = int(job.setting("parameters", "anchor_count"))
ALLOWED_FACTOR = float(job.setting("parameters", "allowed_factor"))   # lowest published / factor to highest x factor
FCENT_MARGIN = float(job.setting("parameters", "fcent_margin"))        # the rule for F_cent
FCENT_LIMITS = tuple(float(v) for v in job.setting("parameters", "fcent_limits"))
SI_TO_CM_MOL = 1000.0                      # 1 m3/kmol = 1000 cm3/mol
# the rate network of the direct and theory studies (rate_network.py); off by default
RATE_NETWORK = bool(job.setting("parameters", "rate_network"))
NETWORK_FILE = job.path_of(job.setting("parameters", "rate_network_file"))
RESPECTH_FOLDER = job.path_of(job.setting("parameters", "respecth_folder"))
NETWORK_SIGMAS = float(job.setting("parameters", "network_sigmas"))
NETWORK_OUT = core.RESULTS / "network"
# the cut of the allowed high end at the collision limit at each anchor (priors.collision_caps); off by default
COLLISION_CAP = bool(job.setting("parameters", "collision_cap"))
# the base point of each mechanism (base_point.py) in place of its published point; off by default
BASE_POINT = bool(job.setting("parameters", "base_point"))
BASE_FILE = OUT / "base_points.csv"


# --- the measurements: anchors and colliders -------------------------------------------------------------------

def anchor_temperatures(measurements):
    """Return ANCHOR_COUNT temperatures at equal steps in 1/T, from the lowest to the highest
    measured temperature."""
    t = measurements["temperature_K"]
    return 1 / np.linspace(1 / t.min(), 1 / t.max(), ANCHOR_COUNT)


def colliders(measurements):
    """Return the reference collider (the diluent with the largest summed mole fraction) and the other
    mixture species."""
    totals = pd.DataFrame([json.loads(m) for m in measurements["mixture"]]).sum()
    reference = totals.idxmax()
    return reference, sorted(set(totals.index) - {reference})


# --- ln k between the anchors --------------------------------------------------------------------------------------

def arrhenius_offset(anchors, change):
    """Return (d_alpha, d_n, d_eps) of the Arrhenius-form change d_alpha + d_n ln T - d_eps / T that goes through the
    given changes of ln k at the three anchors. In Cantera, the change multiplies A by exp(d_alpha), adds d_n to n and
    adds d_eps * R to Ea."""
    t = np.asarray(anchors, dtype=float)
    basis = np.column_stack([np.ones_like(t), np.log(t), -1000 / t])        # 1/T in 1/kK keeps the system well scaled
    d_alpha, d_n, d_eps_kK = np.linalg.solve(basis, np.asarray(change, dtype=float))
    return d_alpha, d_n, d_eps_kK * 1000


def ln_k_offset(anchors, point, published, temperatures):
    """Return ln k - published ln k at temperatures, at a point of the parameters. The change is the Arrhenius-form
    change through (point - published) at the anchors, and it holds at every temperature, also outside the anchors."""
    d_alpha, d_n, d_eps = arrhenius_offset(anchors, np.asarray(point) - np.asarray(published))
    t = np.asarray(temperatures, dtype=float)
    return d_alpha + d_n * np.log(t) - d_eps / t


# --- the published values of one mechanism ---------------------------------------------------------------------------

def load_core_with_atct(name):
    """Return the core of a mechanism with the ATcT enthalpies of step 3."""
    return ct.Solution(str(thermo.OUT / core.core_file(name).name))


def core_reactions_by_key(reactions, name):
    """Return the core reactions of a mechanism, grouped by reaction key:
    {key: [(core index, direction), ...]}. The direction is 1 for a reaction written in the direction of the key and -1
    for one written in reverse. For example, GRI-Mech 3.0 gives 'H + O2 <=> HO2': [(5, 1), (6, 1), (7, 1), (8, 1),
    (9, 1)], with one reaction for each collider."""
    own = reactions[reactions.mechanism == name]
    return {key: list(zip(group["core index"], group["direction"])) for key, group in own.groupby("key", sort=False)}


def ln_k0_name(collider):
    """Return the kind of the low-pressure limit with one collider, for example 'ln k0(AR)'."""
    return f"ln k0({collider})"


def ratio_name(collider, reference):
    """Return the kind of a collider ratio, for example 'ln k0(N2)/k0(AR)'."""
    return f"ln k0({collider})/k0({reference})"


def is_collider_ratio(kind):
    """Return True for a collider ratio such as 'ln k0(N2)/k0(AR)'. Its name also starts with 'ln k0(', as the
    name of a low-pressure limit does, but only a ratio has a '/'."""
    return "/" in kind


def species_name(gas, formula):
    """Return the name of a species in the mechanism; for example, Ar is AR in some files."""
    return next(s for s in gas.species_names if s.upper() == formula.upper())


def rate_terms(reaction, collider=None):
    """Return the rate terms of one reaction, each as a function of T (SI, in the direction of the reaction).
    An Arrhenius reaction gives 'k'. A third-body reaction gives 'k0' for the collider: the low-pressure rate times
    the efficiency of the collider (an explicit collider has efficiency 1 for itself and 0 for another). A fall-off
    reaction also gives 'k_inf'."""
    form = reaction.reaction_type
    if form == "Arrhenius":
        return {"k": reaction.rate}
    body = reaction.third_body
    efficiency = body.efficiencies.get(collider, body.default_efficiency)
    if form == "three-body-Arrhenius":
        return {"k0": lambda t: reaction.rate(t) * efficiency}
    if form.startswith("falloff-"):
        return {"k0": lambda t: reaction.rate.low_rate(t) * efficiency, "k_inf": reaction.rate.high_rate}
    raise ValueError(f"{reaction.equation}: rate form {form} is not handled")


def parameter_kinds(gas, key_reactions):
    """Return the kinds of rate term of a key in a mechanism: ['k'], ['k0'] or ['k0', 'k_inf']."""
    found = [set(rate_terms(gas.reaction(i))) for i, _ in key_reactions]
    equations = [gas.reaction(i).equation for i, _ in key_reactions]
    if any(("k" in f) != ("k" in found[0]) for f in found):
        raise ValueError(f"{equations}: forms with and without a third body")
    if sum("k_inf" in f for f in found) > 1:
        raise ValueError(f"{equations}: more than one fall-off reaction; k_inf and F_cent need a rule")
    return sorted(set().union(*found))


def reaction_order(key, kind):
    """Return the order of k in the direction of the key: the number of reactants, plus one for the
    third body of k0. The kind is 'ln k', 'ln k_inf' or 'ln k0(X)'."""
    return len(key.split(" <=> ")[0].split(" + ")) + kind.startswith("ln k0(")


def rate_units(key, kind):
    """Return the units of the parameter: the units of k in cm, mol and s inside the logarithm."""
    n = reaction_order(key, kind)
    return "ln of " + ("1/s" if n == 1 else f"cm{3 * (n - 1)}/mol{'' if n == 2 else n - 1}/s")


def published_ln_k(gas, key_reactions, key, kind, temperatures):
    """Return the published value of one kind ('ln k', 'ln k_inf' or 'ln k0(X)') of a key, in the direction of the
    key, in cm, mol and s. Return None if k is zero at all temperatures; then the rate has no parameter."""
    if kind.startswith("ln k0("):
        term, collider = "k0", species_name(gas, kind[len("ln k0("):-1])
    else:
        term, collider = kind[len("ln "):], None
    values = []
    for t in temperatures:
        gas.TP = t, ct.one_atm
        kc = gas.equilibrium_constants
        values.append(sum(rate_terms(gas.reaction(i), collider)[term](t) / (kc[i] if direction < 0 else 1.0)
                          for i, direction in key_reactions if term in rate_terms(gas.reaction(i))))
    values = np.array(values) * SI_TO_CM_MOL ** (reaction_order(key, kind) - 1)
    if np.all(values == 0):
        return None
    if np.any(values <= 0):
        raise ValueError(f"{key} {kind}: published k is not positive at some temperatures")
    return np.log(values)


def arrhenius_exponent(rate, temperature):
    """Return the temperature exponent d ln k / d ln T = b + Ea / RT of a Cantera Arrhenius rate at a temperature."""
    return rate.temperature_exponent + rate.activation_energy / (ct.gas_constant * temperature)


def term_rate(reaction, term):
    """Return the Arrhenius rate of a rate term ('k', 'k0' or 'k_inf') of one reaction, as in rate_terms."""
    if term == "k" or reaction.reaction_type == "three-body-Arrhenius":
        return reaction.rate
    return reaction.rate.low_rate if term == "k0" else reaction.rate.high_rate


def kc_exponents(gas):
    """Return d ln Kc / d ln T = dH / RT - dn of every reaction at the state of gas. This is the van 't Hoff equation
    for Kc in concentration units; dn is the change of the number of moles."""
    nu = gas.product_stoich_coeffs - gas.reactant_stoich_coeffs
    return gas.delta_standard_enthalpy / (ct.gas_constant * gas.T) - nu.sum(axis=0)


def published_exponent(gas, key_reactions, key, kind, temperatures):
    """Return the exact temperature exponent d ln k / d ln T of the published value of one kind of a key, in the
    direction of the key. The published k is the sum of the terms k_i of the reactions i of the key (published_ln_k),
    thus d ln k / d ln T = sum_i k_i s_i / sum_i k_i. Here s_i = b_i + Ea_i / RT; for a reaction written in the
    reverse direction, k_i is divided by Kc_i and s_i is less d ln Kc_i / d ln T. Return None if k is zero at all
    temperatures."""
    if kind.startswith("ln k0("):
        term, collider = "k0", species_name(gas, kind[len("ln k0("):-1])
    else:
        term, collider = kind[len("ln "):], None
    values = []
    for t in temperatures:
        gas.TP = t, ct.one_atm
        kc, kc_slope = gas.equilibrium_constants, kc_exponents(gas)
        total, weighted = 0.0, 0.0
        for i, direction in key_reactions:
            reaction = gas.reaction(i)
            terms = rate_terms(reaction, collider)
            if term not in terms:
                continue
            k = terms[term](t) / (kc[i] if direction < 0 else 1.0)
            s = arrhenius_exponent(term_rate(reaction, term), t) - (kc_slope[i] if direction < 0 else 0.0)
            total += k
            weighted += k * s
        values.append(np.nan if total == 0 else weighted / total)
    values = np.array(values)
    return None if np.all(np.isnan(values)) else values


def published_fcent(gas, key_reactions, temperatures):
    """Return F_cent(T) = (1-a) exp(-T/T3) + a exp(-T/T1) + exp(-T2/T) of the Troe reaction of a key.
    A term with T3 or T1 = 0 is 0, as in Cantera. Return None if the key has no Troe reaction."""
    troe = [gas.reaction(i).rate for i, _ in key_reactions if gas.reaction(i).reaction_type == "falloff-Troe"]
    if not troe:
        return None
    a, t3, t1, *t2 = troe[0].falloff_coeffs
    t = np.asarray(temperatures, dtype=float)
    decay = lambda scale: np.exp(-t / scale) if scale != 0 else np.zeros_like(t)
    return (1 - a) * decay(t3) + a * decay(t1) + (np.exp(-t2[0] / t) if t2 and t2[0] != 0 else 0.0)


def ln_kc_of(gas, key_reactions, key, temperatures):
    """Return ln Kc of the key (forward), in mol and cm. The function uses Cantera's equilibrium constant of the first reaction of the key."""
    i, direction = key_reactions[0]
    change_of_moles = len(key.split(" <=> ")[1].split(" + ")) - len(key.split(" <=> ")[0].split(" + "))
    values = []
    for t in temperatures:
        gas.TP = t, ct.one_atm
        values.append(direction * np.log(gas.equilibrium_constants[i]) - change_of_moles * np.log(SI_TO_CM_MOL))
    return np.array(values)


def kc_exponent_of(gas, key_reactions, key, temperatures):
    """Return d ln Kc / d ln T of the key (forward), from the first reaction of the key, as in ln_kc_of. The change of
    units in ln_kc_of is a constant, thus it does not change the exponent."""
    i, direction = key_reactions[0]
    values = []
    for t in temperatures:
        gas.TP = t, ct.one_atm
        values.append(direction * kc_exponents(gas)[i])
    return np.array(values)


def published_values(gas, key_reactions_by_key, anchors, reference, other_colliders):
    """Return the published value of each parameter of one mechanism, one row per parameter:
    (key, kind, anchor_K, units, value). Also return the rates that have no parameter, because their published k0 is
    zero."""
    rows, zero_rates = [], []
    ratio_temperature = 1 / np.mean(1 / anchors)
    for key, key_reactions in key_reactions_by_key.items():
        for term in parameter_kinds(gas, key_reactions):
            kind = ln_k0_name(reference) if term == "k0" else f"ln {term}"
            values = published_ln_k(gas, key_reactions, key, kind, anchors)
            if values is None:
                zero_rates.append((key, kind))
                continue
            rows += [(key, kind, t, rate_units(key, kind), v) for t, v in zip(anchors, values)]
            fcent = published_fcent(gas, key_reactions, anchors) if term == "k_inf" else None
            if fcent is not None:
                rows += [(key, "F_cent", t, "1", v) for t, v in zip(anchors, fcent)]
            if term != "k0":
                continue
            for collider in other_colliders:
                of_collider = published_ln_k(gas, key_reactions, key, ln_k0_name(collider), [ratio_temperature])
                if of_collider is None:
                    zero_rates.append((key, ln_k0_name(collider)))
                    continue
                of_reference = published_ln_k(gas, key_reactions, key, kind, [ratio_temperature])
                rows.append((key, ratio_name(collider, reference), ratio_temperature, "1",
                             float(of_collider[0] - of_reference[0])))
    return rows, zero_rates


# --- the allowed ranges ----------------------------------------------------------------------------------------------

def add_allowed_ranges(table, mean_ln_kc):
    """Each end of the allowed range is the wider of our rule and Nagy. We take the lower of the
    two low ends and the higher of the two high ends. Where Nagy has no range, we use our rule alone."""
    published = table[list(core.MECHANISMS)]
    is_fcent = table["kind"] == "F_cent"
    margin = np.where(is_fcent, FCENT_MARGIN, np.log(ALLOWED_FACTOR))
    table["mechanisms"] = published.notna().sum(axis=1)
    table["rule_low"] = (published.min(axis=1) - margin).where(~is_fcent, (published.min(axis=1) - margin)
                                                                .clip(lower=FCENT_LIMITS[0]))
    table["rule_high"] = (published.max(axis=1) + margin).where(~is_fcent, (published.max(axis=1) + margin)
                                                                 .clip(upper=FCENT_LIMITS[1]))
    table["nagy"], table["nagy_low"], table["nagy_high"] = "", np.nan, np.nan
    for (key, kind), row in nagy2015.TABLE_2.items():
        rate = table.index[(table.key == key) & (table.kind == kind)]
        t = table.loc[rate, "anchor_K"].to_numpy()
        center = nagy2015.ln_k_mean(row, t) + (mean_ln_kc[key] if row[1] < 0 else 0.0)   # reverse row: k = k_row * Kc
        half = nagy2015.f_prior(row, t) * np.log(10)
        inside = nagy2015.inside(row, t)
        table.loc[rate[inside], ["nagy", "nagy_low", "nagy_high"]] = np.column_stack(
            [np.full(inside.sum(), f"Nagy 2015 {row[0]}", dtype=object), center[inside] - half[inside],
             center[inside] + half[inside]])
    table[["nagy_low", "nagy_high"]] = table[["nagy_low", "nagy_high"]].astype(float)
    table["allowed_low"] = table[["rule_low", "nagy_low"]].min(axis=1)
    table["allowed_high"] = table[["rule_high", "nagy_high"]].max(axis=1)
    table["low_from"] = np.where(table["nagy_low"] < table["rule_low"], "Nagy", "rule")
    table["high_from"] = np.where(table["nagy_high"] > table["rule_high"], "Nagy", "rule")


# --- the allowed ranges from the rate network --------------------------------------------------------------------------

def network_window(anchors):
    """Return the lowest and the highest temperature of a value in the rate network: the anchor span, widened by half
    an anchor step in 1/T on each side."""
    inverse = np.sort(1 / np.asarray(anchors, dtype=float))
    half_step = (inverse[-1] - inverse[0]) / (len(inverse) - 1) / 2
    return 1 / (inverse[-1] + half_step), 1 / (inverse[0] - half_step)


def published_of_each(gases, key, kind, temperatures):
    """Return the published ln k of a rate at the temperatures, one row for each mechanism that has it (an empty
    array when none has it). gases maps each mechanism to (Cantera solution, core reactions by key)."""
    rows = []
    for gas, by_key in gases.values():
        if key not in by_key:
            continue
        try:
            values = published_ln_k(gas, by_key[key], key, kind, temperatures)
        except StopIteration:                        # the bath gas of a study is not a species of this mechanism
            continue
        if values is not None:
            rows.append(values)
    return np.array(rows).reshape(len(rows), len(np.atleast_1d(temperatures)))


def mean_ln_kc(gases, key, temperatures):
    """Return the mean ln Kc of a key (forward, mol and cm) over the mechanisms that have it."""
    return np.mean([ln_kc_of(gas, by_key[key], key, temperatures) for gas, by_key in gases.values()
                    if key in by_key], axis=0)


def solved_network(gases, reactions, anchors, colliders):
    """Read the direct and theory studies (ReSpecTh and the input file NETWORK_FILE), make the blocks and solve the
    rate network. Return (network, blocks, ReSpecTh studies, studies of the input file, skipped files). gases maps
    each mechanism to (Cantera solution, core reactions by key)."""
    keys = sorted(reactions.key.unique())
    rules, changes, own_studies = rate_studies.input_file(NETWORK_FILE, keys)
    found, skipped = rate_studies.respecth_studies(RESPECTH_FOLDER, keys)
    unknown = set(changes) - {s["file"] for s in found} - {f for f, _ in skipped}
    if unknown:
        raise ValueError(f"{NETWORK_FILE}: changes to ReSpecTh files that the network does not read: {unknown}")

    def ln_k_in_key(key, direction, temperatures, ln_k):
        return ln_k if direction == 1 else ln_k + mean_ln_kc(gases, key, temperatures)

    published = lambda key, kind, temperatures: published_of_each(gases, key, kind, temperatures)
    blocks = rate_studies.make_blocks(found + own_studies, changes, rules, colliders, ln_k_in_key, published,
                                      network_window(anchors))
    network = rate_network.solve(blocks, anchors, lambda key, kind, t: published(key, kind, t).mean(axis=0))
    return network, blocks, found, own_studies, skipped


def add_network_ranges(table, network, anchors, reference, sigmas):
    """Put the network value into the table at each covered anchor, and make the allowed range there the network
    range (value -+ sigmas standard deviations), widened to contain every published value (your decision,
    2026-12-18). low_from and high_from become 'network', or 'published' when a published value is outside the
    network range on that side. The other rows keep the range of our rule and Nagy. Return the published values
    outside their network range: (mechanism, key, kind, anchor_K, published, network value, standard deviation)."""
    for column in ("network_value", "network_sigma", "network_low", "network_high"):
        table[column] = np.nan
    outside = []
    for i, row in table.iterrows():
        anchor_index = np.flatnonzero(np.isclose(anchors, row.anchor_K))
        if row.kind == "F_cent" or not len(anchor_index):
            continue
        if is_collider_ratio(row.kind):
            collider = row.kind[len("ln k0("):row.kind.index(")")]
            found = rate_network.ratio_value(network, row.key, ln_k0_name(collider), ln_k0_name(reference),
                                             anchor_index[0])
        else:
            found = rate_network.anchor_value(network, row.key, row.kind, anchor_index[0])
        if found is None or not found[2]:
            continue
        value, sigma, _ = found
        low, high = value - sigmas * sigma, value + sigmas * sigma
        published = row[list(core.MECHANISMS)].dropna()
        table.loc[i, ["network_value", "network_sigma", "network_low", "network_high"]] = value, sigma, low, high
        table.loc[i, "allowed_low"], table.loc[i, "allowed_high"] = min(low, published.min()), max(high, published.max())
        table.loc[i, "low_from"] = "network" if low <= published.min() else "published"
        table.loc[i, "high_from"] = "network" if high >= published.max() else "published"
        outside += [(name, row.key, row.kind, row.anchor_K, v, value, sigma) for name, v in published.items()
                    if not low <= v <= high]
    return outside


# --- the base values: the published point or the base point --------------------------------------------------------

@lru_cache(maxsize=1)
def base_file_table():
    """Return the table of BASE_FILE, read one time in each process."""
    if not BASE_FILE.exists():
        raise SystemExit(f"{BASE_FILE} does not exist: with parameters.base_point: true, step 4 writes it")
    return pd.read_csv(BASE_FILE)


def base_values(parameters, name):
    """Return the base values of a mechanism, a Series on the rows of its parameters: the base point of step 4 with
    parameters.base_point: true (base_point.py), else the published values. The base value is the published value
    plus the change of the file, thus a parameter that did not move has exactly its published value."""
    published = parameters.loc[parameters[name].notna(), name].astype(float)
    if not BASE_POINT:
        return published.copy()
    own = base_file_table()
    change = own[own.mechanism == name].set_index("parameter_row")["change"]
    if not change.index.equals(published.index):
        raise SystemExit(f"{BASE_FILE}: the parameters of {name} differ from parameters.csv; run step 4 again")
    return published + change.to_numpy()


# --- main --------------------------------------------------------------------------------------------------------------

COLUMNS = ["key", "kind", "anchor_K", "units", *core.MECHANISMS, "mechanisms", "allowed_low", "allowed_high",
           "rule_low", "rule_high", "nagy", "nagy_low", "nagy_high", "low_from", "high_from"]
