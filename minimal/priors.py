"""The priors: physical laws and expert rules on the rate constants, as linear constraints G p <= h on the active
parameters p of one mechanism.

A prior is a statement about a rate constant that holds without the measurements. The file data/priors.yaml (the job
key priors.priors_file) gives the priors. These sources give the rows of G p <= h:
- Detailed balance (law A1). The reverse rate constant is k_reverse(T) = k(T) / Kc(T), with Kc from the ATcT
  enthalpies of step 3. The simulation already calculates every reverse rate constant in this way, so A1 gives no row
  by itself. It lets a law or a rule on the reverse direction act on the parameters, because
  ln k_reverse(T) = ln k(T) - ln Kc(T), and ln Kc does not depend on p.
- The collision limit (law A2). A bimolecular rate constant is not larger than factor x Z_LJ(T), the Lennard-Jones
  collision rate constant of its two reactants:
      Z_LJ(T) = N_A pi sigma_AB^2 sqrt(8 k_B T / (pi mu)) Omega(2,2)*(T*),   T* = T / (epsilon_AB / k_B),
  with sigma_AB = (sigma_A + sigma_B) / 2, epsilon_AB = sqrt(epsilon_A epsilon_B) and mu the reduced mass. When the
  priors file names a table of published Lennard-Jones sets (lennard_jones_sets, made by lennard_jones_sets.py), Z_LJ
  is the largest value over the combinations of a published set of A and a published set of B at each temperature:
  the uncertainty of the Lennard-Jones parameters widens the limit, so that the limit does not remove a point that the
  transport data of a published mechanism allow. Laws A2 and A4 and the cap of the allowed box use the same Z_LJ. The
  law
  applies in each direction in which the rate term is bimolecular: k and k_inf of A + B, and k0(X) of a dissociation
  AB + X. A termolecular k0, a unimolecular k_inf and F_cent have no collision limit.
- The floor of the temperature exponent (law A3, with one judged value). With form: local (the default), the local
  temperature exponent d ln k / d ln T of a rate term is not smaller than n_min at each temperature of the grid, in
  both directions. In terms of the apparent activation energy Ea(T) = R T d ln k / d ln T, this is Ea(T) >= n_min R T.
  With form: between_anchors (the form of the runs before 2026-12-26), the secant Ea between two neighbouring anchors is
  not lower than that of k = A T^n_min, Ea >= n_min R ln(T_b / T_a) / (1/T_a - 1/T_b). The local form on a grid implies
  the secant form between any two of its temperatures. Detailed balance (A1) gives the reverse exponent:
  d ln k_reverse / d ln T = d ln k / d ln T - d ln Kc / d ln T. The value of n_min is a judgement, not a law: a reaction
  with a barrier has n_min >= 0, and a barrierless reaction can have a weak negative temperature dependence. The
  default n_min = -1 passes every published rate of the three mechanisms.
- The strong-collision limit of k0 (law A4). For each polyatomic dissociation of the constants file of the law
  (strong_collision_limit.constants_file, data/molecular_constants.yaml), k0(X) of each collider X is not larger than
  the strong-collision rate constant of Troe (beta_c = 1) with the upper limit of F_anh F_rot F_rot,int:
      ln k0(X)(T) <= ln Z_LJ(T) + ln_ceiling_over_collision_rate(T)        (strong_collision.py),
  with the same Z_LJ as law A2. F_rot uses eq 15a or 15b of Troe 1979 for a linear or a nonlinear molecule, and the
  internal rotors (the O-O torsion of H2O2) use eqs 8.16-8.18 of Troe 1977. The bound depends on the molecule and not
  on the collider, apart from Z_LJ. The law holds in the direction of the dissociation, which the constants file gives
  (the reverse direction of H + O2 <=> HO2 is the dissociation of HO2). It is tighter than A2 for these terms: the
  bound is below Z_LJ by about 1.3 (H2O2 at 3065 K) to 50 (H2O at 1000 K) in ln k over 1000-3065 K. The geometry of
  each molecule comes from its frequencies; strong_collision.py reports (as a warning) a mechanism whose transport
  data give another geometry.
- Network slopes. The rate network of the direct and theory studies (rate_network.py, the files of the job keys
  parameters.rate_network_file and parameters.respecth_folder) gives ln k at the anchors with its full covariance.
  For each rate that the network covers at two neighbouring anchors a < b, the apparent activation energy
  Ea = f (ln k_b - ln k_a), f = R / (1/T_a - 1/T_b), must be within sigmas standard deviations of the network value.
  The standard deviation is f sqrt(c^T cov c), with c = -1 at a and +1 at b. Thus the correlation of the anchors
  counts: a systematic error that moves a whole study up or down does not change its slope.
- Expert rules: bounds on k at given temperatures, or on the apparent activation energy between two temperatures,
  Ea = R (ln k(T2) - ln k(T1)) / (1/T1 - 1/T2), in either direction of a key.

The temperatures of the laws. With temperature_step_K in the priors file, each law holds at the temperatures of a grid
with this step over [T_lo, T_hi], the temperature range of the simulations (temperature_range.py, from step 4), and at
the temperatures that law_cuts.py added (added_file): a temperature between two grid temperatures where a point of an
earlier step broke a law. With temperatures_K (the form of the runs before 2026-12-26), each law holds at the
temperatures of the list.

Every prior is linear in p. The parameters that are not active stay at their base values q_b (the published values,
or the base point of base_point.py with parameters.base_point: true). At a point p, ln k of a rate term at T is
    ln k(T) = ln k_published(T) + sum over all parameters j of the term of w_j(T) (q_j - published_j),
with q_j = p_j for an active parameter and q_j = base_j for another one. For an anchor, w(T) = [1, ln T, -1000/T]
inv(B), with B the same basis at the three anchors (parameter_space.arrhenius_offset). For the ratio of k0(X) of a
collider X other than the reference collider, w = 1; simulate.Mechanism.set_point multiplies k0(X) by
exp(q_ratio - published_ratio) at every temperature. The local temperature exponent is linear in p in the same way,
with the weights dw/d ln T = [0, 1, 1000/T] inv(B) and 0 for a ratio.

A row without an active parameter is fixed by the base values. The code does not put it in G; it reports it
(fixed_rows), because a fixed row that fails makes every point of the mechanism fail the priors.

The collision limit at an anchor is a limit on the anchor parameter itself, because the weight of the anchor is 1
there and the weight of the other anchors is 0. collision_caps gives this limit for each anchor parameter; step 4 cuts
the high end of the allowed range to it (parameters.collision_cap: true). Thus no point of the allowed box breaks the
collision limit at an anchor.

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
from minimal import strong_collision
from minimal import temperature_range

PRIORS_FILE = job.path_of(job.setting("priors", "priors_file"))
USE_PRIORS = bool(job.setting("priors", "use_priors"))
GAS_CONSTANT_KCAL = ct.gas_constant / 4.184e6              # kcal/mol/K
M3_TO_CM3 = 1.0e6
DIRECTIONS = ("forward", "reverse")
# A coefficient of ln k smaller than this is a rounding error of the anchor weights, not a dependence on a parameter.
ROUNDING = 1e-12
# The temperature exponent of the published rates in the rows of the floor (law A3): "exact" (the Arrhenius terms of the
# mechanism) or "central_difference" (the rows of runs before the exact exponent).
EXPONENT = job.setting("priors", "exponent")
if EXPONENT not in ("exact", "central_difference"):
    raise ValueError(f"priors.exponent is {EXPONENT!r}; it must be exact or central_difference")
# The step in ln T of the central difference of the published ln k (EXPONENT central_difference).
CENTRAL_DIFFERENCE_STEP = 1e-4
# The folder of the temperatures that law_cuts.py adds to the grid of the laws: one file for each mechanism, thus the
# jobs of the mechanisms can run at the same time.
ADDED_FOLDER = space.OUT / "added_law_temperatures"


@dataclass
class Priors:
    """The rows G p <= h of one mechanism on its active parameters (the columns are problem.rows), with a name and a
    source for each row. For a row of a law at one temperature, laws gives the law without the temperature (the same
    text for each temperature of the law) and temperatures gives the temperature; another row has its name as its law
    and nan as its temperature. fixed_rows are the rows without an active parameter: (name, source, published value -
    bound), which must be <= 0."""
    G: np.ndarray
    h: np.ndarray
    names: list
    sources: list
    fixed_rows: list = field(default_factory=list)
    laws: list = field(default_factory=list)
    temperatures: np.ndarray = field(default_factory=lambda: np.zeros(0))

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


def lennard_jones_choices(given, gas):
    """Return {species name of the mechanism: [Lennard-Jones sets]} for the collision limits: the set of the table
    lennard_jones of the priors file first, then each published set of the file lennard_jones_sets (its rows with
    used = true, lennard_jones_sets.py) that differs from it. Without lennard_jones_sets, each species has one set."""
    choices = {space.species_name(gas, s): [value] for s, value in (given.get("lennard_jones") or {}).items()
               if any(n.upper() == s.upper() for n in gas.species_names)}
    if given.get("lennard_jones_sets"):
        table = pd.read_csv(job.path_of(given["lennard_jones_sets"]))
        table = table[table.used.astype(str).str.lower() == "true"]
        for name in gas.species_names:
            for row in table[table.species.str.upper() == name.upper()].itertuples():
                value = {"sigma_angstrom": float(row.sigma_angstrom), "epsilon_over_k_K": float(row.epsilon_over_k_K)}
                if value not in choices.setdefault(name, []):
                    choices[name].append(value)
    return choices


def ln_largest_collision_rate(pair, temperatures, choices, molar_masses):
    """Return the largest ln Z_LJ(T) (ln_collision_rate) at each temperature over the combinations of a set of the
    first species and a set of the second species (choices: {species: [sets]}). Two equal species have one set."""
    a, b = pair
    if a == b:
        combinations = [{a: x} for x in choices[a]]
    else:
        combinations = [{a: x, b: y} for x in choices[a] for y in choices[b]]
    return np.max([ln_collision_rate(pair, temperatures, sets, molar_masses) for sets in combinations], axis=0)


# --- ln k of one rate term as a linear function of p -------------------------------------------------------------

def anchor_basis(temperatures):
    """Return the basis [1, ln T, -1000/T] of the Arrhenius-form change at temperatures (one row each)."""
    t = np.asarray(temperatures, dtype=float)
    return np.column_stack([np.ones_like(t), np.log(t), -1000 / t])


def anchor_basis_slope(temperatures):
    """Return d/d ln T of the basis [1, ln T, -1000/T]: [0, 1, 1000/T] (one row for each temperature)."""
    t = np.asarray(temperatures, dtype=float)
    return np.column_stack([np.zeros_like(t), np.ones_like(t), 1000 / t])


def anchor_weights(anchors, temperatures):
    """Return w (one row for each temperature, one column for each anchor): the change of ln k at T for a unit
    change of ln k at one anchor, with the Arrhenius-form offset of parameter_space.arrhenius_offset."""
    return anchor_basis(temperatures) @ np.linalg.inv(anchor_basis(anchors))


def anchor_weight_slopes(anchors, temperatures):
    """Return dw/d ln T (one row for each temperature, one column for each anchor): the change of the local
    temperature exponent d ln k / d ln T at T for a unit change of ln k at one anchor. It is d_n + d_eps / T of the
    Arrhenius-form change d_alpha + d_n ln T - d_eps / T."""
    return anchor_basis_slope(temperatures) @ np.linalg.inv(anchor_basis(anchors))


def term_parts(kind, reference):
    """Return (the kind of the anchors, the kind of the ratio or None) of a rate term. 'ln k0(N2)' with the reference
    collider Ar uses the anchors of 'ln k0(Ar)' and the ratio 'ln k0(N2)/k0(Ar)'."""
    if not kind.startswith("ln k0(") or kind == space.ln_k0_name(reference):
        return kind, None
    collider = kind[len("ln k0("):-1]
    return space.ln_k0_name(reference), space.ratio_name(collider, reference)


def term_weights(context, key, kind, temperatures, slope):
    """Return [(parameter row, weight at each temperature)] for every parameter of a rate term: the anchors of the
    term and, for k0(X) of another collider, its ratio. The weight is the change of ln k (slope False) or of
    d ln k / d ln T (slope True) for a unit change of the parameter. Return None when the term has no anchors."""
    table = context["table"]
    anchor_kind, ratio_kind = term_parts(kind, context["reference"])
    anchors = table[(table.key == key) & (table.kind == anchor_kind)].sort_values("anchor_K")
    if anchors.empty:
        return None
    of_anchors = anchor_weight_slopes if slope else anchor_weights
    w = of_anchors(anchors.anchor_K.to_numpy(), temperatures)
    found = [(row, w[:, j]) for j, row in enumerate(anchors.index)]
    if ratio_kind is not None:
        ratio = table[(table.key == key) & (table.kind == ratio_kind)].index
        if len(ratio):
            found.append((ratio[0], np.full(len(w), 0.0 if slope else 1.0)))
    return found


def central_difference_exponent(context, key, kind, direction, temperatures):
    """Return the central difference in ln T of the published ln k of a rate term in a direction, with the step
    CENTRAL_DIFFERENCE_STEP. The rows of the floor used this value before they used the exact exponent. Return None
    when the mechanism has no published value of the term."""
    t = np.asarray(temperatures, dtype=float)
    up = published_term(context, key, kind, direction, t * np.exp(CENTRAL_DIFFERENCE_STEP), slope=False)
    down = published_term(context, key, kind, direction, t * np.exp(-CENTRAL_DIFFERENCE_STEP), slope=False)
    return None if up is None else (up - down) / (2 * CENTRAL_DIFFERENCE_STEP)


def published_term(context, key, kind, direction, temperatures, slope, exponent=None):
    """Return the published ln k of a rate term in a direction (slope False), or its local temperature exponent
    d ln k / d ln T (slope True). With exponent "exact" (the default of the job, EXPONENT), the exponent comes from the
    Arrhenius terms of the mechanism (space.published_exponent), and in the reverse direction it is less
    d ln Kc / d ln T (space.kc_exponent_of). With exponent "central_difference", it is central_difference_exponent.
    Return None when the mechanism has no published value of the term."""
    gas, reactions = context["gas"], context["key_reactions"][key]
    t = np.asarray(temperatures, dtype=float)
    if slope and (exponent or EXPONENT) == "central_difference":
        return central_difference_exponent(context, key, kind, direction, t)
    if slope:
        exponent = space.published_exponent(gas, reactions, key, kind, t)
        if exponent is None or direction == "forward":
            return exponent
        return exponent - space.kc_exponent_of(gas, reactions, key, t)
    ln_k = space.published_ln_k(gas, reactions, key, kind, t)
    if ln_k is None or direction == "forward":
        return ln_k
    return ln_k - space.ln_kc_of(gas, reactions, key, t)


def linear_form(context, key, kind, direction, temperatures, slope=False):
    """Return (A, b, varied) with A p + b = ln k(T) (slope False) or d ln k / d ln T at T (slope True), for the rate
    term (key, kind) in a direction, at temperatures. The parameters that are not active are at their base values
    (module docstring). varied is False when no active parameter changes this rate term. Return None when the
    mechanism has no published value of the term."""
    t = np.asarray(temperatures, dtype=float)
    weights = term_weights(context, key, kind, t, slope)
    if weights is None:
        return None
    published = published_term(context, key, kind, direction, t, slope)
    if published is None:
        return None
    columns, base, published_values = context["columns"], context["base"], context["published_values"]
    A = np.zeros((len(t), len(columns)))
    offset = np.zeros(len(t))
    for row, w in weights:
        if row in columns:
            A[:, columns[row]] += w
        offset += w * (base[row] - published_values[row])
    # At an anchor T_a, the weight of the other anchors is 0 only to about 1e-14 in floating point. Without this, a
    # row on two anchors that the active parameters do not change gets a coefficient of about 1e-14 on an active
    # anchor of the same rate, and the row counts as a row on that parameter, not as a fixed row.
    A[np.abs(A) < ROUNDING] = 0.0
    b = published + offset - A @ base[list(columns)].to_numpy()
    return A, b, bool(np.any(A))


def linear_ln_k(context, key, kind, direction, temperatures):
    """Return (A, b, varied) with ln k(T) = A p + b for the rate term (key, kind) in a direction, at temperatures
    (linear_form)."""
    return linear_form(context, key, kind, direction, temperatures)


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


def context_of(name, parameters, rows, base):
    """Return what the rows need for one mechanism: its parameters, the columns of its active parameters (rows), its
    base values (base, a Series on the rows of its parameters), its published values, its core with the ATcT
    enthalpies and the reference collider."""
    table = parameters[parameters[name].notna()]
    reference = table.kind[table.kind.str.startswith("ln k0(") & ~table.kind.str.contains("/")]
    reference = reference.iloc[0][len("ln k0("):-1] if len(reference) else None
    reactions = pd.read_csv(core.OUT / "reactions.csv")
    return {"table": table, "columns": {row: j for j, row in enumerate(rows)}, "base": base,
            "published_values": table[name], "gas": space.load_core_with_atct(name),
            "key_reactions": space.core_reactions_by_key(reactions, name), "reference": reference}


def law_temperatures(given, temperature_step=None, name=None):
    """Return the temperatures of the laws: the grid over [T_lo, T_hi] with the step temperature_step, or else with
    the step temperature_step_K of the priors file, or else the list temperatures_K of the priors file. With a grid
    and a mechanism name, the temperatures that law_cuts.py added for the mechanism (added_temperatures) are in the
    list too."""
    step = temperature_step if temperature_step is not None else given.get("temperature_step_K")
    if step is not None:
        found = temperature_range.grid(*temperature_range.law_range(), float(step))
        return found if name is None else np.union1d(found, added_temperatures(name))
    return np.asarray(given["temperatures_K"], dtype=float)


def added_file(name):
    """Return the file of the temperatures that law_cuts.py added for mechanism name: one row for each break."""
    return ADDED_FOLDER / f"{core.core_file(name).stem}.csv"


def added_temperatures(name):
    """Return the temperatures that law_cuts.py added to the laws of mechanism name (added_file), or none."""
    if not added_file(name).exists():
        return np.zeros(0)
    return np.unique(pd.read_csv(added_file(name)).temperature_K.to_numpy(dtype=float))


def uses_grid(path=PRIORS_FILE):
    """Return True when the priors file gives the laws on a temperature grid (temperature_step_K)."""
    return yaml.safe_load(Path(path).read_text()).get("temperature_step_K") is not None


def priors_of(problem, path=PRIORS_FILE, temperature_step=None):
    """Return the Priors of a problem (problem.Problem) from the priors file, with the parameters that are not active
    at their base values. temperature_step replaces the grid step of the priors file (the 1 K check of step 9)."""
    return rows_of(problem.name, problem.parameters, problem.rows, problem.base_values, path, temperature_step)


def rows_of(name, parameters, rows, base, path=PRIORS_FILE, temperature_step=None, temperatures=None):
    """Return the Priors of mechanism name on the parameters rows, with the other parameters at base (a Series on the
    rows of the parameters of the mechanism). The laws hold at the temperatures of law_temperatures, or only at
    temperatures when it is given (law_cuts.py evaluates the laws between the grid temperatures in this way)."""
    given = yaml.safe_load(Path(path).read_text())
    if temperatures is None:
        temperatures = law_temperatures(given, temperature_step, name)
    temperatures = np.asarray(temperatures, dtype=float)
    laws = given.get("laws") or {}
    directions = DIRECTIONS if laws.get("detailed_balance", True) else ("forward",)
    context = context_of(name, parameters, rows, base)
    gas = context["gas"]
    G, h, names, sources, fixed, row_laws, row_temperatures = [], [], [], [], [], [], []

    def add(A, b, bound, name, source, law=None, at=None):
        """Add the rows A p + b <= bound, one for each row of A. law is the law without the temperature and at the
        temperature of each row, for the rows of a law on the temperatures; without them, a row is its own law."""
        laws_of = [law] * len(name) if law is not None else list(name)
        at = at if at is not None else np.full(len(name), np.nan)
        for a_row, b_value, bound_value, row_name, row_law, t in zip(A, b, bound, name, laws_of, at):
            if np.any(a_row):
                G.append(a_row), h.append(bound_value - b_value), names.append(row_name), sources.append(source)
                row_laws.append(row_law), row_temperatures.append(t)
            else:
                fixed.append((row_name, source, float(b_value - bound_value)))

    choices = lennard_jones_choices(given, gas)
    molar_masses = dict(zip(gas.species_names, gas.molecular_weights))

    limit = laws.get("collision_limit") or {}
    if limit.get("apply", False):
        factor = float(limit.get("factor", 1.0))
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
                bound = ln_largest_collision_rate(pair, temperatures, choices, molar_masses) + np.log(factor)
                add(A, b, bound, [f"collision limit: {key}, {kind}, {direction}, at {t:g} K" for t in temperatures],
                    "law A2", f"collision limit: {key}, {kind}, {direction}", temperatures)

    strong = laws.get("strong_collision_limit") or {}
    if strong.get("apply", False):
        constants = strong_collision.constants_of(job.path_of(strong["constants_file"]))
        geometry = {s.name.upper(): {s.transport.geometry: 1} for s in gas.species() if s.transport is not None}
        strong_collision.check_transport_geometry(constants, geometry, "the mechanism")
        terms = rate_terms_of(context["table"], context["reference"])
        for dissociation in constants["dissociations"]:
            key, direction = dissociation["rate_term"], dissociation["direction"]
            if direction not in directions:
                raise ValueError(f"strong-collision limit of {key}: the reverse direction needs "
                                 "laws.detailed_balance: true")
            colliders = [kind for term_key, kind in terms if term_key == key and kind.startswith("ln k0(")]
            if not colliders:
                continue
            ceiling = strong_collision.ln_ceiling_over_collision_rate(dissociation, constants, temperatures)
            molecule = space.species_name(gas, dissociation["molecule"])
            for kind in colliders:
                pair = term_species(key, kind, direction, gas)
                if len(pair) != 2 or pair[0] != molecule:
                    raise ValueError(f"strong-collision limit: {key}, {kind}, {direction} has the reactants {pair}, "
                                     f"not {dissociation['molecule']} and one collider")
                found = linear_ln_k(context, key, kind, direction, temperatures)
                if found is None:
                    continue
                A, b, _ = found
                bound = ln_largest_collision_rate(pair, temperatures, choices, molar_masses) + ceiling
                add(A, b, bound,
                    [f"strong-collision limit: {key}, {kind}, {direction}, at {t:g} K" for t in temperatures],
                    "law A4", f"strong-collision limit: {key}, {kind}, {direction}", temperatures)

    floor = laws.get("activation_energy_floor") or {}
    if floor.get("apply", False):
        n_min = float(floor["temperature_exponent"])
        kinds = set(floor.get("kinds", ["ln k"]))
        local = floor.get("form", "between_anchors") == "local"
        for key, kind in rate_terms_of(context["table"], context["reference"]):
            if kind not in kinds:
                continue
            anchor_kind, _ = term_parts(kind, context["reference"])
            anchors = np.sort(context["table"][(context["table"].key == key)
                                               & (context["table"].kind == anchor_kind)].anchor_K.to_numpy())
            for direction in floor.get("directions", DIRECTIONS):
                if direction not in directions:
                    continue
                if local:
                    # d ln k / d ln T >= n_min, written as -(A p + b) <= -n_min
                    found = linear_form(context, key, kind, direction, temperatures, slope=True)
                    if found is None:
                        continue
                    A, b, _ = found
                    add(-A, -b, np.full(len(temperatures), -n_min),
                        [f"temperature-exponent floor: {key}, {kind}, {direction}, at {t:g} K, d ln k / d ln T >= "
                         f"{n_min:g}" for t in temperatures], "law A3",
                        f"temperature-exponent floor: {key}, {kind}, {direction}, d ln k / d ln T >= {n_min:g}",
                        temperatures)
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

    n = len(rows)
    return Priors(np.array(G).reshape(-1, n), np.array(h), names, sources, fixed, row_laws,
                  np.array(row_temperatures, dtype=float))


# --- the collision limit at the anchors: the cut of the allowed box ------------------------------------------------

def collision_caps(table, gases, path=PRIORS_FILE):
    """Return the collision cap of each row of the parameters table (nan for a row without one), with the laws of the
    priors file. For an anchor parameter j of a bimolecular rate term at the anchor T_a,
        cap_j = min over the mechanisms and the directions of ln Z(T_a) + ln factor (forward) and
                ln Z_reverse(T_a) + ln factor + ln Kc(T_a) (reverse),
    because ln k(T_a) = p_j and ln k_reverse = ln k - ln Kc (detailed balance). A direction that is not bimolecular
    gives no value. The minimum over the mechanisms is taken because their ln Kc differ a little (their entropies and
    heat capacities differ); thus the cap holds in every mechanism. gases maps each mechanism to (Cantera solution,
    core reactions by key). Only the kinds ln k, ln k_inf and ln k0 of the reference collider have anchors; a
    collider ratio and F_cent have no cap."""
    given = yaml.safe_load(Path(path).read_text())
    laws = given.get("laws") or {}
    limit = laws.get("collision_limit") or {}
    caps = np.full(len(table), np.nan)
    if not limit.get("apply", False):
        return caps
    directions = [d for d in limit.get("directions", DIRECTIONS)
                  if d in (DIRECTIONS if laws.get("detailed_balance", True) else ("forward",))]
    factor = float(limit.get("factor", 1.0))
    for position, (_, row) in enumerate(table.iterrows()):
        if row.kind == "F_cent" or space.is_collider_ratio(row.kind):
            continue
        values = []
        for gas, by_key in gases.values():
            if row.key not in by_key:
                continue
            choices = lennard_jones_choices(given, gas)
            molar_masses = dict(zip(gas.species_names, gas.molecular_weights))
            for direction in directions:
                pair = term_species(row.key, row.kind, direction, gas)
                if len(pair) != 2:
                    continue
                value = ln_largest_collision_rate(pair, [row.anchor_K], choices, molar_masses)[0] + np.log(factor)
                if direction == "reverse":
                    value += space.ln_kc_of(gas, by_key[row.key], row.key, [row.anchor_K])[0]
                values.append(value)
        if values:
            caps[position] = min(values)
    return caps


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
        report(problem, priors, problem.base[None, :], "the base point")
        verified = job.OUT / f"{problem.stem}_verified_points.npz"
        if verified.exists():
            with np.load(verified) as saved:
                report(problem, priors, saved["point"], f"the points of {verified.name}")


if __name__ == "__main__":
    main()
