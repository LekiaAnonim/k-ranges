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
usage: python parameter_space.py
"""
import json

import cantera as ct
import numpy as np
import pandas as pd

import core
import thermo
from priors import nagy2015

OUT = core.HERE / "results" / "parameters"
ANCHOR_COUNT = 3
ALLOWED_FACTOR = 2.0                       # the rule: lowest published value / 2 to highest * 2
FCENT_MARGIN = 0.2                         # the rule for F_cent
FCENT_LIMITS = (0.05, 1.0)
SI_TO_CM_MOL = 1000.0                      # 1 m3/kmol = 1000 cm3/mol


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


# --- main --------------------------------------------------------------------------------------------------------------

COLUMNS = ["key", "kind", "anchor_K", "units", *core.MECHANISMS, "mechanisms", "allowed_low", "allowed_high",
           "rule_low", "rule_high", "nagy", "nagy_low", "nagy_high", "low_from", "high_from"]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    reactions = pd.read_csv(core.OUT / "reactions.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    anchors = anchor_temperatures(measurements)
    reference, other_colliders = colliders(measurements)
    reverse_nagy_keys = [key for (key, _), row in nagy2015.TABLE_2.items() if row[1] < 0]

    rows, zero_rates, ln_kc = [], [], {key: [] for key in reverse_nagy_keys}
    for name in core.MECHANISMS:
        gas = load_core_with_atct(name)
        by_key = core_reactions_by_key(reactions, name)
        values, zero = published_values(gas, by_key, anchors, reference, other_colliders)
        rows += [(name, *row) for row in values]
        zero_rates += [(name, *rate) for rate in zero]
        for key in reverse_nagy_keys:
            ln_kc[key].append(ln_kc_of(gas, by_key[key], key, anchors))

    long = pd.DataFrame(rows, columns=["mechanism", "key", "kind", "anchor_K", "units", "value"])
    table = long.pivot(index=["key", "kind", "anchor_K", "units"], columns="mechanism", values="value").reset_index()
    # The row order is fixed: for each key, the rate parameters first and then the collider ratios, each group in
    # alphabetical order of the kind. Later steps refer to a parameter by its row in parameters.csv.
    table = (table.assign(is_ratio=table["kind"].map(is_collider_ratio))
             .sort_values(["key", "is_ratio", "kind", "anchor_K"]).drop(columns="is_ratio").reset_index(drop=True))
    add_allowed_ranges(table, {key: np.mean(values, axis=0) for key, values in ln_kc.items()})
    table[COLUMNS].to_csv(OUT / "parameters.csv", index=False)
    pd.DataFrame(zero_rates, columns=["mechanism", "key", "kind"]).to_csv(OUT / "zero_rates.csv", index=False)

    print(f"anchors {', '.join(f'{t:.0f}' for t in anchors)} K; reference collider {reference}; "
          f"other colliders {', '.join(other_colliders)}")
    print("published k0 zero, no parameter: " + ("; ".join(f"{m}: {k} {d}" for m, k, d in zero_rates) or "none"))
    for key, values in ln_kc.items():
        print(f"ln Kc of {key}, for its reverse Nagy row: largest spread between the mechanisms {np.ptp(values, axis=0).max():.4f}")
    group = table["kind"].where(~table["kind"].map(is_collider_ratio), "collider ratios")
    for kind, part in table.groupby(group, sort=False):
        print(f"{kind}: {part.groupby(['key', 'kind']).ngroups} rates, {len(part)} parameters; "
              + "; ".join(f"{name} {part[name].notna().sum()}" for name in core.MECHANISMS))
    print(f"all: {len(table)} parameters; " + "; ".join(f"{name} {table[name].notna().sum()}" for name in core.MECHANISMS)
          + f"; a Nagy range at {(table.nagy != '').sum()} anchors, wider than the rule at "
          + f"{((table.low_from == 'Nagy') | (table.high_from == 'Nagy')).sum()}")


if __name__ == "__main__":
    main()
