"""The priors: physical laws and expert rules on the rate constants, as linear constraints G p <= h on the active
parameters p of one mechanism.

A prior is a statement about a rate constant that holds without the measurements. The file data/priors.yaml (the job
key priors.priors_file) gives the priors. Three sources give the rows of G p <= h:
- Detailed balance (law A1). The reverse rate constant is k_reverse(T) = k(T) / Kc(T), with Kc from the ATcT
  enthalpies of step 3. The simulation already calculates every reverse rate constant in this way, so A1 gives no row
  by itself. It lets a law or a rule on the reverse direction act on the parameters, because
  ln k_reverse(T) = ln k(T) - ln Kc(T), and ln Kc does not depend on p.
- The collision limit (law A2). A bimolecular rate constant is not larger than factor x Z_LJ(T), the Lennard-Jones
  collision rate constant of its two reactants:
      Z_LJ(T) = N_A pi sigma_AB^2 sqrt(8 k_B T / (pi mu)) Omega(2,2)*(T*),   T* = T / (epsilon_AB / k_B),
  with sigma_AB = (sigma_A + sigma_B) / 2, epsilon_AB = sqrt(epsilon_A epsilon_B) and mu the reduced mass. The law
  applies in each direction in which the rate term is bimolecular: k and k_inf of A + B, and k0(X) of a dissociation
  AB + X. A termolecular k0, a unimolecular k_inf and F_cent have no collision limit.
- The activation-energy floor (law A3, with one judged value). The apparent activation energy of a rate between two
  neighbouring anchors is not lower than that of k = A T^n_min, that is Ea >= n_min R ln(T_b / T_a) / (1/T_a - 1/T_b),
  in both directions. Detailed balance (A1) gives Ea_forward - Ea_reverse = dU, the reaction energy from the ATcT Kc.
  Thus the floor of the reverse direction is Ea_forward >= dU + floor for an endothermic reaction. The value of n_min is a
  judgement, not a law: a reaction with a barrier has n_min >= 0, and a barrierless reaction can have a weak negative
  temperature dependence. The default n_min = -1 passes every published rate of the three mechanisms.
- Network slopes. The rate network of the direct and theory studies (rate_network.py, the files of the job keys
  parameters.rate_network_file and parameters.respecth_folder) gives ln k at the anchors with its full covariance.
  For each rate that the network covers at two neighbouring anchors a < b, the apparent activation energy
  Ea = f (ln k_b - ln k_a), f = R / (1/T_a - 1/T_b), must be within sigmas standard deviations of the network value.
  The standard deviation is f sqrt(c^T cov c), with c = -1 at a and +1 at b. Thus the correlation of the anchors
  counts: a systematic error that moves a whole study up or down does not change its slope.
- Expert rules: bounds on k at given temperatures, or on the apparent activation energy between two temperatures,
  Ea = R (ln k(T2) - ln k(T1)) / (1/T1 - 1/T2), in either direction of a key.

Every prior is linear in p. At a point p, ln k of a rate term at a temperature T is
    ln k(T) = ln k_published(T) + w(T) . (p_anchors - published_anchors) [+ (p_ratio - published_ratio)],
with w(T) = [1, ln T, -1000/T] inv(B) and B the same basis at the three anchors (parameter_space.arrhenius_offset).
An anchor that is not active stays at its published value, so only the active anchors get a coefficient. The ratio
term is only for k0(X) of a collider X other than the reference collider; simulate.Mechanism.set_point multiplies
k0(X) by exp(p_ratio - published_ratio) at every temperature.

A row without an active parameter is fixed by the published values. The code does not put it in G; it reports it
(fixed_rows), because a fixed row that fails makes every point of the mechanism fail the priors.

run (from k_ranges): python -m minimal.priors [JOB_FILE] prints the rows of each selected mechanism and checks the
published point and the points of verified_points.npz against them.
"""
import sys
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

if __name__ == "__main__" and len(sys.argv) > 1:
    import os
    os.environ["K_RANGES_JOB"] = str(Path(sys.argv[1]).resolve())

import cantera as ct
import numpy as np
import pandas as pd
import yaml

from minimal import core
from minimal import job
from minimal import parameter_space as space

PRIORS_FILE = job.path_of(job.setting("priors", "priors_file"))
USE_PRIORS = bool(job.setting("priors", "use_priors"))
GAS_CONSTANT_KCAL = ct.gas_constant / 4.184e6              # kcal/mol/K
M3_TO_CM3 = 1.0e6
DIRECTIONS = ("forward", "reverse")
# A coefficient of ln k smaller than this is a rounding error of the anchor weights, not a dependence on a parameter.
ROUNDING = 1e-12


@dataclass
class Priors:
    """The rows G p <= h of one mechanism on its active parameters (the columns are problem.rows), with a name and a
    source for each row. fixed_rows are the rows without an active parameter: (name, source, published value - bound),
    which must be <= 0."""
    G: np.ndarray
    h: np.ndarray
    names: list
    sources: list
    fixed_rows: list = field(default_factory=list)

    def excess(self, points):
        """Return G p - h for each point (one row of points for each point); a value > 0 fails the prior."""
        return np.atleast_2d(points) @ self.G.T - self.h

    def holds_at(self, points, tolerance=1e-9):
        """Return True for each point that satisfies every row."""
        return np.all(self.excess(points) <= tolerance, axis=1)


# --- the collision limit (law A2) -----------------------------------------------------------------------------------

def collision_integral(t_star):
    """Return the reduced collision integral Omega(2,2)*(T*) of the Lennard-Jones potential, with the fit of Neufeld,
    Janzen and Aziz, J. Chem. Phys. 57 (1972) 1100, equation 5 with the constants of table I for Omega(2,2)*."""
    return 1.16145 * t_star ** -0.14874 + 0.52487 * np.exp(-0.77320 * t_star) + 2.16178 * np.exp(-2.43787 * t_star)


def ln_collision_rate(pair, temperatures, lennard_jones, molar_masses):
    """Return ln Z_LJ(T) of two species in cm3/mol/s. lennard_jones gives sigma (angstrom) and epsilon / k_B (K) of
    each species; molar_masses gives kg/kmol."""
    a, b = (lennard_jones[s] for s in pair)
    sigma = 0.5 * (a["sigma_angstrom"] + b["sigma_angstrom"]) * 1e-10                                      # m
    epsilon_over_k = np.sqrt(a["epsilon_over_k_K"] * b["epsilon_over_k_K"])                               # K
    ma, mb = (molar_masses[s] for s in pair)
    reduced_mass = ma * mb / (ma + mb) / ct.avogadro                                                       # kg
    t = np.asarray(temperatures, dtype=float)
    speed = np.sqrt(8 * ct.boltzmann * t / (np.pi * reduced_mass))                                         # m/s
    rate = ct.avogadro / 1000 * np.pi * sigma ** 2 * speed * collision_integral(t / epsilon_over_k)        # m3/mol/s
    return np.log(rate * M3_TO_CM3)


# --- ln k of one rate term as a linear function of p -------------------------------------------------------------

def anchor_weights(anchors, temperatures):
    """Return w (one row for each temperature, one column for each anchor): the change of ln k at T for a unit
    change of ln k at one anchor, with the Arrhenius-form offset of parameter_space.arrhenius_offset."""
    a = np.asarray(anchors, dtype=float)
    t = np.asarray(temperatures, dtype=float)
    basis = lambda x: np.column_stack([np.ones_like(x), np.log(x), -1000 / x])
    return basis(t) @ np.linalg.inv(basis(a))


def term_parts(kind, reference):
    """Return (the kind of the anchors, the kind of the ratio or None) of a rate term. 'ln k0(N2)' with the reference
    collider Ar uses the anchors of 'ln k0(Ar)' and the ratio 'ln k0(N2)/k0(Ar)'."""
    if not kind.startswith("ln k0(") or kind == space.ln_k0_name(reference):
        return kind, None
    collider = kind[len("ln k0("):-1]
    return space.ln_k0_name(reference), space.ratio_name(collider, reference)


def linear_ln_k(context, key, kind, direction, temperatures):
    """Return (A, b, varied) with ln k(T) = A p + b for the rate term (key, kind) in a direction, at temperatures.
    varied is False when no active parameter changes this rate term. Return None when the mechanism has no
    published value of the term."""
    table, columns = context["table"], context["columns"]
    anchor_kind, ratio_kind = term_parts(kind, context["reference"])
    anchors = table[(table.key == key) & (table.kind == anchor_kind)].sort_values("anchor_K")
    if anchors.empty:
        return None
    t = np.asarray(temperatures, dtype=float)
    published = space.published_ln_k(context["gas"], context["key_reactions"][key], key, kind, t)
    if published is None:
        return None
    A = np.zeros((len(t), len(columns)))
    w = anchor_weights(anchors.anchor_K.to_numpy(), t)
    for j, row in enumerate(anchors.index):
        if row in columns:
            A[:, columns[row]] += w[:, j]
    if ratio_kind is not None:
        ratio = table[(table.key == key) & (table.kind == ratio_kind)].index
        if len(ratio) and ratio[0] in columns:
            A[:, columns[ratio[0]]] += 1.0
    # At an anchor T_a, the weight of the other anchors is 0 only to about 1e-14 in floating point. Without this, a
    # row on two anchors that the active parameters do not change gets a coefficient of about 1e-14 on an active
    # anchor of the same rate, and the row counts as a row on that parameter, not as a fixed row.
    A[np.abs(A) < ROUNDING] = 0.0
    active_published = context["published"]
    b = published - A @ active_published
    if direction == "reverse":
        b = b - space.ln_kc_of(context["gas"], context["key_reactions"][key], key, t)
    return A, b, bool(np.any(A))


def term_species(key, kind, direction, gas):
    """Return the species of the reactant side of a rate term in a direction (with the collider for k0), as names of
    the mechanism. A side written as 'OH + OH' gives ['OH', 'OH']."""
    side = key.split(" <=> ")[0 if direction == "forward" else 1].split(" + ")
    if kind.startswith("ln k0("):
        side = side + [kind[len("ln k0("):-1]]
    return [space.species_name(gas, s) for s in side]


def rate_terms_of(table, reference):
    """Return the rate terms (key, kind) of the parameters of a mechanism: ln k, ln k_inf, ln k0 of the reference
    collider, and ln k0(X) of each other collider X that has a ratio parameter."""
    terms = []
    for (key, kind), _ in table.groupby(["key", "kind"], sort=False):
        if kind == "F_cent":
            continue
        if space.is_collider_ratio(kind):
            kind = space.ln_k0_name(kind[len("ln k0("):kind.index(")")])
        terms.append((key, kind))
    return terms


# --- the rows of one mechanism -----------------------------------------------------------------------------------

@lru_cache(maxsize=1)
def network_solution():
    """Return the rate network of step 4 (parameter_space.solved_network) and its anchors. The network is the same
    for every mechanism, so the code solves it one time."""
    measured = pd.read_csv(core.MEASUREMENTS)
    anchors = space.anchor_temperatures(measured)
    reference, others = space.colliders(measured)
    reactions = pd.read_csv(core.OUT / "reactions.csv")
    gases = {name: (space.load_core_with_atct(name), space.core_reactions_by_key(reactions, name))
             for name in core.MECHANISMS}
    return space.solved_network(gases, reactions, anchors, [reference, *others])[0], anchors


def context_of(problem):
    """Return what the rows need for one mechanism: its parameters, the columns of its active parameters, its core
    with the ATcT enthalpies and the reference collider."""
    table = problem.parameters[problem.parameters[problem.name].notna()]
    reference = table.kind[table.kind.str.startswith("ln k0(") & ~table.kind.str.contains("/")]
    reference = reference.iloc[0][len("ln k0("):-1] if len(reference) else None
    reactions = pd.read_csv(core.OUT / "reactions.csv")
    return {"table": table, "columns": {row: j for j, row in enumerate(problem.rows)},
            "published": problem.published, "gas": space.load_core_with_atct(problem.name),
            "key_reactions": space.core_reactions_by_key(reactions, problem.name), "reference": reference}


def priors_of(problem, path=PRIORS_FILE):
    """Return the Priors of a problem (problem.Problem) from the priors file."""
    given = yaml.safe_load(Path(path).read_text())
    temperatures = np.asarray(given["temperatures_K"], dtype=float)
    laws = given.get("laws") or {}
    directions = DIRECTIONS if laws.get("detailed_balance", True) else ("forward",)
    context = context_of(problem)
    gas = context["gas"]
    G, h, names, sources, fixed = [], [], [], [], []

    def add(A, b, bound, name, source):
        """Add the rows A p + b <= bound, one for each row of A."""
        for a_row, b_value, bound_value, row_name in zip(A, b, bound, name):
            if np.any(a_row):
                G.append(a_row), h.append(bound_value - b_value), names.append(row_name), sources.append(source)
            else:
                fixed.append((row_name, source, float(b_value - bound_value)))

    limit = laws.get("collision_limit") or {}
    if limit.get("apply", False):
        factor = float(limit.get("factor", 1.0))
        lennard_jones = {space.species_name(gas, s): v for s, v in given["lennard_jones"].items()
                         if any(n.upper() == s.upper() for n in gas.species_names)}
        molar_masses = dict(zip(gas.species_names, gas.molecular_weights))
        for key, kind in rate_terms_of(context["table"], context["reference"]):
            for direction in limit.get("directions", DIRECTIONS):
                if direction not in directions:
                    continue
                pair = term_species(key, kind, direction, gas)
                if len(pair) != 2:
                    continue
                found = linear_ln_k(context, key, kind, direction, temperatures)
                if found is None:
                    continue
                A, b, _ = found
                bound = ln_collision_rate(pair, temperatures, lennard_jones, molar_masses) + np.log(factor)
                add(A, b, bound, [f"collision limit: {key}, {kind}, {direction}, at {t:g} K" for t in temperatures],
                    "law A2")

    floor = laws.get("activation_energy_floor") or {}
    if floor.get("apply", False):
        n_min = float(floor["temperature_exponent"])
        kinds = set(floor.get("kinds", ["ln k"]))
        for key, kind in rate_terms_of(context["table"], context["reference"]):
            if kind not in kinds:
                continue
            anchor_kind, _ = term_parts(kind, context["reference"])
            anchors = np.sort(context["table"][(context["table"].key == key)
                                               & (context["table"].kind == anchor_kind)].anchor_K.to_numpy())
            for direction in floor.get("directions", DIRECTIONS):
                if direction not in directions:
                    continue
                for t_a, t_b in zip(anchors[:-1], anchors[1:]):
                    found = linear_ln_k(context, key, kind, direction, [t_a, t_b])
                    if found is None:
                        continue
                    A, b, _ = found
                    factor = GAS_CONSTANT_KCAL / (1 / t_a - 1 / t_b)
                    lowest = n_min * factor * np.log(t_b / t_a)          # the Ea of T^n_min between the anchors
                    # -Ea <= -lowest
                    add([-factor * (A[1] - A[0])], [-factor * (b[1] - b[0])], [-lowest],
                        [f"Ea floor: {key}, {kind}, {direction}, between {t_a:g} and {t_b:g} K, Ea >= {lowest:.2f} "
                         f"kcal/mol"], "law A3")

    slopes = laws.get("network_slopes") or {}
    if slopes.get("apply", False):
        network, anchors = network_solution()
        sigmas = float(slopes.get("sigmas", 2.0))
        for key, kind in network.rates:
            index = network.index(key, kind)
            for low, high in zip(range(len(anchors) - 1), range(1, len(anchors))):
                if not (network.covered[index[low]] and network.covered[index[high]]):
                    continue
                found = linear_ln_k(context, key, kind, "forward", anchors[[low, high]])
                if found is None:
                    continue
                A, b, _ = found
                factor = GAS_CONSTANT_KCAL / (1 / anchors[low] - 1 / anchors[high])
                c = np.zeros(len(anchors))
                c[high], c[low] = 1.0, -1.0
                centre = factor * c @ network.value[index]
                half = sigmas * factor * np.sqrt(c @ network.covariance[np.ix_(index, index)] @ c)
                a_ea, b_ea = factor * (A[1] - A[0]), factor * (b[1] - b[0])
                label = (f"network slope: {key}, {kind}, Ea between {anchors[low]:g} and {anchors[high]:g} K "
                         f"= {centre:.2f} +- {half:.2f} kcal/mol")
                add([a_ea, -a_ea], [b_ea, -b_ea], [centre + half, -(centre - half)],
                    [f"{label}, max", f"{label}, min"], "rate network")

    for rule in given.get("rules") or []:
        if rule.get("direction", "forward") not in directions:
            raise ValueError(f"rule {rule['id']}: the reverse direction needs laws.detailed_balance: true")
        found = linear_ln_k(context, rule["key"], rule.get("kind", "ln k"), rule.get("direction", "forward"),
                            rule["temperatures_K"])
        if found is None:
            continue
        A, b, _ = found
        source = f"rule {rule['id']}" + (f" ({rule['source']})" if rule.get("source") else "")
        label = f"rule {rule['id']}: {rule['key']}, {rule.get('kind', 'ln k')}, {rule.get('direction', 'forward')}"
        if rule["quantity"] == "k":
            temperatures_of_rule = rule["temperatures_K"]
            for sign, bound_key in ((1.0, "max"), (-1.0, "min")):
                if rule.get(bound_key) is None:
                    continue
                bound = np.full(len(A), sign * np.log(float(rule[bound_key])))
                add(sign * A, sign * b, bound,
                    [f"{label}, k {bound_key} at {t:g} K" for t in temperatures_of_rule], source)
        elif rule["quantity"] == "activation_energy":
            t1, t2 = rule["temperatures_K"]
            factor = GAS_CONSTANT_KCAL / (1 / t1 - 1 / t2)                     # kcal/mol per unit of ln k
            a_ea, b_ea = factor * (A[1] - A[0]), factor * (b[1] - b[0])
            for sign, bound_key in ((1.0, "max"), (-1.0, "min")):
                if rule.get(bound_key) is None:
                    continue
                add([sign * a_ea], [sign * b_ea], [sign * float(rule[bound_key])],
                    [f"{label}, Ea {bound_key} between {t1:g} and {t2:g} K"], source)
        else:
            raise ValueError(f"rule {rule['id']}: quantity must be k or activation_energy")

    n = len(problem.rows)
    return Priors(np.array(G).reshape(-1, n), np.array(h), names, sources, fixed)


# --- the rows that the programs of steps 8, 9 and 10 use ----------------------------------------------------------------

def step_rows(problem, p):
    """Return (G, b) of the rows G s <= b on a step s from the point p. b = h - G p for a row that holds at p. For a
    row that fails at p, b = 0: the step must not make it fail by more. ln k is exactly linear in p, thus a step that
    satisfies these rows needs no margin and no test by simulation. Without priors, G and b have no rows."""
    priors = problem.prior_rows
    if priors is None:
        return np.zeros((0, len(p))), np.zeros(0)
    return priors.G, np.maximum(priors.h - priors.G @ p, 0.0)


def rows_on_edge(problem, point, tolerance):
    """Return the names of the rows that hold the point: G p is not above h and within tolerance of h, where the
    tolerance of a row is the change of G p when each parameter moves by tolerance x its allowed width."""
    priors = problem.prior_rows
    if priors is None:
        return []
    slack = priors.h - priors.G @ point
    return [name for name, s, g in zip(priors.names, slack, priors.G) if -1e-9 <= s <= tolerance * (np.abs(g) @ problem.width)]


# --- a check of the published point and the verified points -----------------------------------------------------------

def report(problem, priors, points, label):
    """Print how many points fail the priors and the rows that fail most."""
    excess = priors.excess(points)
    failing = excess > 1e-9
    print(f"{problem.name}: {label}: {int(np.any(failing, axis=1).sum())} of {len(points)} points fail the priors")
    worst = np.argsort(-excess.max(axis=0))
    for r in worst[:8]:
        if excess[:, r].max() <= 1e-9:
            break
        print(f"    {priors.names[r]}: fails at {int(failing[:, r].sum())} points, largest excess "
              f"{excess[:, r].max():.3f}")


def main():
    """Print the rows of each selected mechanism and check the published point and the verified points."""
    from minimal import problem as pr
    for name in job.setting("run", "selected_mechanisms"):
        problem = pr.problem_of(name)
        priors = priors_of(problem)
        print(f"{name}: {len(priors.h)} rows on {len(problem.rows)} active parameters, "
              f"{len(priors.fixed_rows)} rows without an active parameter")
        for row_name, source, value in priors.fixed_rows:
            if value > 1e-9:
                print(f"    the published values fail {row_name} by {value:.3f} ({source})")
        report(problem, priors, problem.published[None, :], "the published point")
        verified = job.OUT / f"{problem.stem}_verified_points.npz"
        if verified.exists():
            with np.load(verified) as saved:
                report(problem, priors, saved["point"], f"the points of {verified.name}")


if __name__ == "__main__":
    main()
