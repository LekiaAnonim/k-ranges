"""This is the check of step 4: it checks the parameters, the point of each mechanism and ln k between the
anchors.

For each mechanism and each of its rates in results/parameters/parameters.csv:
1. The own anchor values in the file must equal parameter_space.published_ln_k of the mechanism (within SAME_LIMIT).
2. At a random point in the allowed range (seed SEED), own ln k(T) + ln_k_offset must go through the point at the
   anchors (within SAME_LIMIT). Thus the anchor values are the values that the simulation will use.
3. The own values must be inside the allowed range, at least ln 2 from each end.
For the collider ratios and F_cent, the check uses Cantera's own rates, not parameter_space.rate_terms:
4. Each own ln k0(X)/k0(Ar) must equal the ratio of the low-pressure rate constants in X and in Ar, from Cantera's
   rates of progress in X (or Ar) with a trace of the reactants at LOW_PRESSURE. For a fall-off reaction, the check
   divides out Cantera's own fall-off factor F and 1 + Pr. The limit is RATIO_LIMIT, because the trace reactants add
   a little to [M].
5. Each own F_cent must equal Cantera's fall-off function at the reduced pressure where the Troe F equals F_cent,
   log10 Pr = 0.4 + 0.67 log10 F_cent (within SAME_LIMIT).
6. The own ratios must be at least ln 2 from each allowed end, and the own F_cent at least FCENT_MARGIN, unless the
   end is a limit.
For the ranges of Nagy et al. 2015 (priors/nagy2015.py), the check does three more tests; priors/check_nagy2015.py
checks f(T) itself:
7. The Nagy range must be at exactly the anchors inside its temperature range, its ends must be ln k_mean -+ f ln 10,
   and the allowed range must be the union of our rule and Nagy.
8. For a reverse Nagy row, ln Kc of parameter_space.ln_kc_of (direction and units) must equal
   ln(k_forward / k_reverse) of Cantera's rate constants of the same reaction (within 1e-6).
9. The check reports, without a limit, the position of each own value in the Nagy range (-1 and +1 are the ends) in
   prior_positions.csv, because a published mechanism can be outside the evaluated uncertainty. It also reports the
   anchors where Nagy widens our rule.
The check also reports the effect of the own shape, without a limit. For each rate of two or more mechanisms, at the
same anchor values (the mean of the own values), it gives the largest difference of ln k between two mechanisms
between the anchors, at GRID_POINTS temperatures at equal steps in 1/T over the measured temperatures.
Run parameter_space.py first. This check writes results/parameters/check.csv, shapes.csv, check_other_kinds.csv and
prior_positions.csv.
With the rate network (parameters.rate_network: true), an anchor with a network value has the allowed range of the
network, widened to contain every published value. Checks 3, 6 and the union of check 7 are for our rule, thus they
skip these anchors; checks/check_rate_network.py checks them.
usage (from k_ranges): python -m checks.check_parameter_space
"""
import cantera as ct
import numpy as np
import pandas as pd

from minimal import core
from minimal import parameter_space as space
from minimal import nagy2015

SAME_LIMIT = 1e-9                                           # in ln k
RATIO_LIMIT = 1e-7                                          # in ln
TRACE = 1e-9                                                # mole fraction of each reactant in the ratio check
LOW_PRESSURE = 1e-3                                         # Pa
GRID_POINTS = 200
SEED = 0
def is_ln_k(kinds):
    """Return True for ln k, ln k0(R) and ln k_inf, and False for the collider ratios and F_cent."""
    return kinds.str.startswith("ln ") & ~kinds.map(space.is_collider_ratio)


def low_limit_k0(gas, key_reactions, key, collider, temperature):
    """Return the k0 of a key with one collider (SI), from Cantera's rates of progress in that collider."""
    reactants = key.split(" <=> ")[0].split(" + ")
    mixture = {collider: 1.0}
    for species in reactants:
        mixture[species] = mixture.get(species, 0.0) + TRACE
    gas.TPX = temperature, LOW_PRESSURE, mixture
    concentration = dict(zip(gas.species_names, gas.concentrations))
    third_body = gas.third_body_concentrations
    total = 0.0
    for i, direction in key_reactions:
        rate = (gas.forward_rates_of_progress if direction > 0 else gas.reverse_rates_of_progress)[i]
        reaction = gas.reaction(i)
        if reaction.reaction_type.startswith("falloff-"):
            reduced = reaction.rate.low_rate(temperature) * third_body[i] / reaction.rate.high_rate(temperature)
            rate *= (1 + reduced) / reaction.rate.falloff_function(temperature, third_body[i])
        total += rate
    return total / np.prod([concentration[s] for s in reactants]) / concentration[collider]


def fcent_by_cantera(gas, key_reactions, fcent, temperature):
    """Return Cantera's Troe F at the reduced pressure where F = F_cent."""
    rate = next(gas.reaction(i).rate for i, _ in key_reactions if gas.reaction(i).reaction_type == "falloff-Troe")
    reduced = 10 ** (0.4 + 0.67 * np.log10(fcent))
    return rate.falloff_function(temperature, reduced * rate.high_rate(temperature) / rate.low_rate(temperature))


def check_other_kinds(parameters, reactions):
    """Do checks 4 to 6, and print the published collider ratios and F_cent of each mechanism."""
    rows = []
    others = parameters[~is_ln_k(parameters.kind)]
    for name in core.MECHANISMS:
        gas, by_key = space.load_core_with_atct(name), space.core_reactions_by_key(reactions, name)
        for _, row in others.dropna(subset=[name]).iterrows():
            own, low, high = row[name], row.allowed_low, row.allowed_high
            from_network = "network_value" in row and pd.notna(row.network_value)
            if row.kind == "F_cent":
                miss = abs(fcent_by_cantera(gas, by_key[row.key], own, row.anchor_K) - own)
                limit, margin = SAME_LIMIT, min(own - low if low > space.FCENT_LIMITS[0] else np.inf,
                                                high - own if high < space.FCENT_LIMITS[1] else np.inf)
                needed = space.FCENT_MARGIN
            else:
                collider = row.kind.split("(")[1].split(")")[0]
                ratio = (low_limit_k0(gas, by_key[row.key], row.key, collider, row.anchor_K)
                         / low_limit_k0(gas, by_key[row.key], row.key, "AR", row.anchor_K))
                miss, limit, margin, needed = abs(np.log(ratio) - own), RATIO_LIMIT, min(own - low, high - own), np.log(2)
                if from_network:
                    margin = np.inf                  # the network range, not our rule (check_rate_network.py)
            rows.append({"mechanism": name, "key": row.key, "kind": row.kind, "anchor_K": row.anchor_K, "own": own,
                         "cantera_miss": miss, "passes": miss <= limit and margin >= needed - SAME_LIMIT, "margin": margin})
    check = pd.DataFrame(rows)
    check.to_csv(space.OUT / "check_other_kinds.csv", index=False)
    for (name, is_fcent), part in check.groupby(["mechanism", check.kind == "F_cent"], sort=False):
        print(f"{name}: {'F_cent' if is_fcent else 'collider ratios'}: {len(part)} values; largest miss to Cantera "
              f"{part.cantera_miss.max():.1e} (limit {SAME_LIMIT if is_fcent else RATIO_LIMIT:.0e}); smallest margin "
              f"{part.margin.min():.3f} -> {'pass' if part.passes.all() else 'FAIL'}")
    print("\nown collider ratios k0(X)/k0(Ar) (at T_REF) and F_cent of each mechanism:")
    shown = others.copy()
    for name in core.MECHANISMS:
        shown[name] = np.where(shown.kind == "F_cent", shown[name], np.exp(shown[name]))
    shown["kind"] = shown.kind.str.replace("ln ", "")
    print(shown[["key", "kind", "anchor_K", *core.MECHANISMS]].round({"anchor_K": 0, **{n: 3 for n in core.MECHANISMS}})
          .to_string(index=False))


def check_priors(parameters, reactions):
    """Do checks 7 to 9 for the Nagy 2015 ranges, and report the position of the own values in them."""
    worst_end, wrong_source = 0.0, 0
    ruled = parameters[parameters.network_value.isna()] if "network_value" in parameters else parameters
    union_miss = max((ruled.allowed_low - ruled[["rule_low", "nagy_low"]].min(axis=1)).abs().max(),
                     (ruled.allowed_high - ruled[["rule_high", "nagy_high"]].max(axis=1)).abs().max())
    for (key, kind), row in nagy2015.TABLE_2.items():
        rate = parameters[(parameters.key == key) & (parameters.kind == kind)]
        t = rate["anchor_K"].to_numpy()
        use = nagy2015.inside(row, t)
        wrong_source += int(np.sum(rate["nagy_low"].notna().to_numpy() != use))
        half = nagy2015.f_prior(row, t[use]) * np.log(10)
        center = (rate["nagy_low"].to_numpy()[use] + rate["nagy_high"].to_numpy()[use]) / 2
        worst_end = max(worst_end, np.max(np.abs(rate["nagy_high"].to_numpy()[use] - rate["nagy_low"].to_numpy()[use]
                                                 - 2 * half), initial=0))
        if row[1] > 0:
            worst_end = max(worst_end, np.max(np.abs(center - nagy2015.ln_k_mean(row, t[use])), initial=0))
    print(f"Nagy 2015 ranges: anchors with the wrong source {wrong_source}; largest miss of the ends "
          f"{worst_end:.1e}; allowed = union of the rule and Nagy, largest miss {union_miss:.1e} -> "
          f"{'pass' if wrong_source == 0 and worst_end <= SAME_LIMIT and union_miss <= SAME_LIMIT else 'FAIL'}")

    kc_miss = 0.0
    for name in core.MECHANISMS:
        gas, by_key = space.load_core_with_atct(name), space.core_reactions_by_key(reactions, name)
        for (key, kind), row in nagy2015.TABLE_2.items():
            if row[1] > 0:
                continue
            i, direction = by_key[key][0]
            change_of_moles = len(key.split(" <=> ")[1].split(" + ")) - len(key.split(" <=> ")[0].split(" + "))
            for t in parameters.loc[(parameters.key == key) & (parameters.kind == kind), "anchor_K"]:
                gas.TP = t, ct.one_atm
                ratio = gas.forward_rate_constants[i] / gas.reverse_rate_constants[i]   # = Kc, SI, as the file writes it
                from_rates = direction * np.log(ratio) - change_of_moles * np.log(space.SI_TO_CM_MOL)
                kc_miss = max(kc_miss, abs(from_rates - space.ln_kc_of(gas, by_key[key], key, [t])[0]))
    print(f"ln Kc of a reverse Nagy row against ln(k_forward / k_reverse) of Cantera: largest miss {kc_miss:.1e} -> "
          f"{'pass' if kc_miss <= 1e-6 else 'FAIL'}")

    rows = []
    for _, rate in parameters[parameters.nagy_low.notna()].iterrows():
        half, center = (rate.nagy_high - rate.nagy_low) / 2, (rate.nagy_high + rate.nagy_low) / 2
        for name in core.MECHANISMS:
            if pd.notna(rate[name]):
                rows.append({"key": rate.key, "kind": rate.kind, "anchor_K": rate.anchor_K, "nagy": rate.nagy,
                             "mechanism": name, "position": (rate[name] - center) / half})
    positions = pd.DataFrame(rows)
    positions.to_csv(space.OUT / "prior_positions.csv", index=False)
    outside = positions[positions.position.abs() > 1]
    print(f"own values in the Nagy ranges (position: -1 and +1 are the ends): {len(positions)} values, "
          f"{len(outside)} outside (reported, not a limit)")
    if len(outside):
        print(outside.round({"anchor_K": 0, "position": 2}).to_string(index=False))
    widened = parameters[(parameters.low_from == "Nagy") | (parameters.high_from == "Nagy")]
    print(f"\nanchors where Nagy widens the rule: {len(widened)} of {parameters.nagy_low.notna().sum()} Nagy anchors")
    print(widened.assign(rule_half=(widened.rule_high - widened.rule_low) / 2 / np.log(10),
                         nagy_half=(widened.nagy_high - widened.nagy_low) / 2 / np.log(10))
          [["key", "kind", "anchor_K", "low_from", "high_from", "rule_half", "nagy_half"]]
          .round({"anchor_K": 0, "rule_half": 2, "nagy_half": 2}).to_string(index=False))
    print("(half-widths in log10 k)")


def main():
    all_parameters = pd.read_csv(space.OUT / "parameters.csv")
    parameters = all_parameters[is_ln_k(all_parameters.kind)]
    reactions = pd.read_csv(core.OUT / "reactions.csv")
    measurements = pd.read_csv(core.MEASUREMENTS)
    grid = 1 / np.linspace(1 / measurements["temperature_K"].min(), 1 / measurements["temperature_K"].max(), GRID_POINTS)
    random = np.random.default_rng(SEED)
    rows, curves = [], {}
    for name in core.MECHANISMS:
        gas, by_key = space.load_core_with_atct(name), space.core_reactions_by_key(reactions, name)
        for (key, kind), rate in parameters.dropna(subset=[name]).groupby(["key", "kind"], sort=False):
            anchors, own = rate["anchor_K"].to_numpy(), rate[name].to_numpy()
            file_miss = np.max(np.abs(space.published_ln_k(gas, by_key[key], key, kind, anchors) - own))
            point = random.uniform(rate["allowed_low"], rate["allowed_high"])
            through_miss = np.max(np.abs(own + space.ln_k_offset(anchors, point, own, anchors) - point))
            ruled = rate["network_value"].isna().to_numpy() if "network_value" in rate else np.ones(len(rate), bool)
            margin = min(np.min((own - rate["allowed_low"].to_numpy())[ruled], initial=np.inf),
                         np.min((rate["allowed_high"].to_numpy() - own)[ruled], initial=np.inf))
            rows.append({"mechanism": name, "key": key, "kind": kind, "file_miss": file_miss,
                         "through_point_miss": through_miss, "smallest_margin": margin})
            common = rate[list(core.MECHANISMS)].mean(axis=1).to_numpy()
            curves[(key, kind, name)] = (space.published_ln_k(gas, by_key[key], key, kind, grid)
                                         + space.ln_k_offset(anchors, common, own, grid))
    check = pd.DataFrame(rows)
    check.to_csv(space.OUT / "check.csv", index=False)
    for name, part in check.groupby("mechanism", sort=False):
        print(f"{name}: {len(part)} rates; own values in the file: largest miss {part.file_miss.max():.1e} -> "
              f"{'pass' if part.file_miss.max() <= SAME_LIMIT else 'FAIL'}; through a random point: largest miss "
              f"{part.through_point_miss.max():.1e} -> {'pass' if part.through_point_miss.max() <= SAME_LIMIT else 'FAIL'}; "
              f"smallest margin to the allowed ends {part.smallest_margin.min():.4f} (ln 2 = {np.log(2):.4f}) -> "
              f"{'pass' if part.smallest_margin.min() >= np.log(2) - SAME_LIMIT else 'FAIL'}")

    shapes = []
    for key, kind in parameters[["key", "kind"]].drop_duplicates().itertuples(index=False):
        found = {name: c for (k, d, name), c in curves.items() if (k, d) == (key, kind)}
        if len(found) > 1:
            stack = np.array(list(found.values()))
            spread = stack.max(axis=0) - stack.min(axis=0)
            worst = int(np.argmax(spread))
            shapes.append({"key": key, "kind": kind, "mechanisms": len(found), "largest_difference": spread[worst],
                           "at_K": grid[worst]})
    shapes = pd.DataFrame(shapes).sort_values("largest_difference", ascending=False)
    shapes.to_csv(space.OUT / "shapes.csv", index=False)
    print("\nsame anchor values, different own shapes: the largest difference of ln k between the mechanisms")
    print(shapes.round({"largest_difference": 3, "at_K": 0}).to_string(index=False))
    print()
    check_other_kinds(all_parameters, reactions)
    print()
    check_priors(all_parameters, reactions)


if __name__ == "__main__":
    main()
