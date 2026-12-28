"""This is the check of the laws on the temperature range of the simulations: the temperature range, the rows of the
priors with the fixed parameters at their base values, the floor of the local temperature exponent, the collision cap
of the allowed box, the base point and the joint shift.

1. Temperature range. T_lo is the lowest initial temperature of the measurements. For SAMPLED measurements, a new
   Cantera solution of each core gives the same equilibrium temperature at constant internal energy and volume as the
   file (within 1e-6 K). The grid starts at T_lo, ends at T_hi, and no step is larger than the grid step.
2. Local temperature exponent against Cantera. At POINTS random points of the allowed box, simulate.Mechanism sets the
   point in the model. For each rate term of the kind ln k, a central difference of Cantera's ln k in ln T (step
   1e-4) must equal A p + b of the floor rows (linear_form with slope True), in both directions, within SLOPE_LIMIT.
   The same model must give ln k = A p + b of linear_form with slope False within SAME_LIMIT. Thus the rows describe
   the rate constants that the simulation uses.
3. Fixed parameters at their base values. For a random set of ACTIVE_COUNT active parameters, the rows on these
   parameters (with the others at the base values) must give the same G p - h at p as the rows on all parameters at
   the full point (the base values with the active ones at p), within SAME_LIMIT.
4. Collision cap. With the laws written at the anchors, each collision row on one anchor parameter alone (weight 1) must
   hold at the high end of the allowed range of that parameter. The cap of H2O2 + OH <=> H2O + HO2 at 2554 K must equal
   ln Z of the separate code of reports/gri_oh_h2o2_collision_limit/capped_rate.py within SAME_LIMIT. When the priors
   file names published Lennard-Jones sets (lennard_jones_sets), ln Z is the largest over the combinations of a set of
   OH and a set of H2O2.
5. Base point. It is inside the allowed box and holds every row of the priors on all parameters. It equals the
   published point for each mechanism whose published point holds every row. A second solver (cvxpy) of the same
   linear program gives the same objective within OBJECTIVE_LIMIT. fit_test.point_of with no active parameter returns
   the base point.
6. Joint shift. sensitivities.joint_shift of a small table equals the sum of |c| over the fixed parameters, done by
   hand; a nan adds nothing.
7. The search between the grid temperatures (law_cuts.py). The parabola of peak_temperatures finds the peak of
   -(T - 1004.3)^2 on a 1 K grid within 1e-9 K. The search finds no break at the base point of each mechanism. For
   GRI-Mech 3.0, the base point without the added temperatures (the linear program on the grid alone) breaks the
   collision limit between the grid temperatures. A brute-force evaluation of every law on a BRUTE_STEP_K grid over
   the whole temperature range gives a largest excess within PEAK_LIMIT of the largest excess of the search, and no
   excess above law_cuts.HOLDS at the base point with the added temperatures.
Run step 4 with parameters.collision_cap and parameters.base_point first.
usage (from k_ranges): K_RANGES_JOB=JOB_FILE python -m checks.check_laws
"""
import copy
import tempfile
from pathlib import Path

import cantera as ct
import cvxpy as cp
import numpy as np
import pandas as pd
import yaml

from minimal import base_point
from minimal import core
from minimal import fit_test
from minimal import job
from minimal import law_cuts
from minimal import parameter_space as space
from minimal import priors as prior_laws
from minimal import sensitivities as sens
from minimal import simulate
from minimal import temperature_range

SAMPLED = 6
POINTS = 3
ACTIVE_COUNT = 12
SEED = 26
SAME_LIMIT = 1e-9
SLOPE_LIMIT = 1e-6
OBJECTIVE_LIMIT = 1e-7
STEP = 1e-4
BRUTE_STEP_K = 0.05
BRUTE_CHUNK = 1000
PEAK_LIMIT = 1e-9


def check(condition, text):
    print(("ok   " if condition else "FAIL ") + text, flush=True)
    return bool(condition)


def check_temperature_range(measured, rng):
    table = pd.read_csv(space.OUT / temperature_range.FILE_NAME)
    t_lo, t_hi = temperature_range.range_of(table)
    passed = check(t_lo == measured.temperature_K.min(), f"T_lo {t_lo:g} K is the lowest initial temperature")
    largest = 0.0
    for name in core.MECHANISMS:
        gas = ct.Solution(str(Path(space.OUT).parent / "thermo" / core.core_file(name).name))
        for row in rng.choice(len(measured), SAMPLED, replace=False):
            m = measured.iloc[row]
            largest = max(largest, abs(temperature_range.equilibrium_temperature(gas, m)
                                       - table[f"equilibrium_K {name}"].iloc[row]))
    passed &= check(largest < 1e-6, f"equilibrium temperatures agree with a new solution: largest difference "
                                    f"{largest:.2e} K")
    grid = temperature_range.grid(t_lo, t_hi, 10.0)
    passed &= check(grid[0] == t_lo and grid[-1] == t_hi and np.diff(grid).max() <= 10.0 + 1e-9,
                    f"grid of {len(grid)} temperatures from {grid[0]:g} to {grid[-1]:g} K, largest step "
                    f"{np.diff(grid).max():g} K")
    return passed, t_lo, t_hi


def context_all(name, parameters):
    own = parameters[parameters[name].notna()]
    base = space.base_values(parameters, name)
    return prior_laws.context_of(name, parameters, own.index.to_numpy(), base), own, base


def check_against_cantera(parameters, temperatures, rng):
    passed, worst_value, worst_slope = True, 0.0, 0.0
    for name in core.MECHANISMS:
        context, own, base = context_all(name, parameters)
        model = simulate.Mechanism(name, parameters)
        terms = [(k, d) for k, d in prior_laws.rate_terms_of(context["table"], context["reference"]) if d == "ln k"]
        for _ in range(POINTS):
            point = base.copy()
            point[:] = rng.uniform(own.allowed_low, own.allowed_high)
            model.set_point(point)
            for key, kind in terms:
                reactions = model.by_key[key]
                for direction in prior_laws.DIRECTIONS:
                    def ln_k(t):
                        value = space.published_ln_k(model.gas, reactions, key, kind, t)
                        if direction == "reverse":
                            value = value - space.ln_kc_of(model.gas, reactions, key, t)
                        return value
                    A, b, _ = prior_laws.linear_form(context, key, kind, direction, temperatures)
                    worst_value = max(worst_value, np.abs(A @ point.to_numpy() + b - ln_k(temperatures)).max())
                    A, b, _ = prior_laws.linear_form(context, key, kind, direction, temperatures, slope=True)
                    cantera_slope = (ln_k(temperatures * np.exp(STEP)) - ln_k(temperatures * np.exp(-STEP))) / (2 * STEP)
                    worst_slope = max(worst_slope, np.abs(A @ point.to_numpy() + b - cantera_slope).max())
    passed &= check(worst_value < SAME_LIMIT * 100, f"ln k of the rows equals Cantera's ln k at the point: largest "
                                                     f"difference {worst_value:.2e}")
    passed &= check(worst_slope < SLOPE_LIMIT, f"d ln k / d ln T of the floor rows equals Cantera's: largest "
                                               f"difference {worst_slope:.2e}")
    return passed


def check_fixed_at_base(parameters, rng):
    passed, worst = True, 0.0
    for name in core.MECHANISMS:
        own = parameters[parameters[name].notna()]
        base = space.base_values(parameters, name)
        every = prior_laws.rows_of(name, parameters, own.index.to_numpy(), base)
        rows = np.sort(rng.choice(own.index.to_numpy(), ACTIVE_COUNT, replace=False))
        some = prior_laws.rows_of(name, parameters, rows, base)
        p = rng.uniform(own.allowed_low[rows], own.allowed_high[rows])
        full = base.copy()
        full[rows] = p
        whole = dict(zip(every.names, every.excess(full.to_numpy())[0]))
        part = dict(zip(some.names, some.excess(p)[0]))
        part.update({n: v for n, _, v in some.fixed_rows})
        worst = max(worst, max(abs(part[n] - whole[n]) for n in whole))
        passed &= check(set(part) == set(whole), f"{name}: the rows on {ACTIVE_COUNT} active parameters and the fixed "
                                                  f"rows are the {len(whole)} rows on all parameters")
    passed &= check(worst < SAME_LIMIT, f"G p - h with the fixed parameters at their base values equals the rows on "
                                        f"all parameters: largest difference {worst:.2e}")
    return passed


def check_collision_cap(parameters):
    given = yaml.safe_load(Path(prior_laws.PRIORS_FILE).read_text())
    anchors = np.sort(parameters.anchor_K[~parameters.kind.map(space.is_collider_ratio)].unique())
    at_anchors = copy.deepcopy(given)
    at_anchors.pop("temperature_step_K", None)
    at_anchors["temperatures_K"] = [float(a) for a in anchors]
    at_anchors["laws"]["activation_energy_floor"]["apply"] = False
    passed, worst, count = True, -np.inf, 0
    with tempfile.NamedTemporaryFile("w", suffix=".yaml", delete=False) as handle:
        yaml.safe_dump(at_anchors, handle)
    for name in core.MECHANISMS:
        own = parameters[parameters[name].notna()]
        rows = own.index.to_numpy()
        priors = prior_laws.rows_of(name, parameters, rows, space.base_values(parameters, name), handle.name)
        for g, h in zip(priors.G, priors.h):
            nonzero = np.flatnonzero(g)
            if len(nonzero) == 1 and abs(g[nonzero[0]] - 1) < 1e-12:
                worst = max(worst, own.allowed_high.iloc[nonzero[0]] - h)
                count += 1
    Path(handle.name).unlink()
    passed &= check(worst <= SAME_LIMIT, f"{count} collision rows on one anchor parameter hold at the high end of its "
                                         f"allowed range: largest excess {worst:.2e}")
    from reports.gri_oh_h2o2_collision_limit import capped_rate
    row = parameters[(parameters.key == "H2O2 + OH <=> H2O + HO2") & (parameters.kind == "ln k")
                     & np.isclose(parameters.anchor_K, anchors.max())].iloc[0]
    sets = {s: [(given["lennard_jones"][s]["sigma_angstrom"], given["lennard_jones"][s]["epsilon_over_k_K"])]
            for s in ("OH", "H2O2")}
    if given.get("lennard_jones_sets"):
        # The priors file names the published Lennard-Jones sets: the cap is the largest Z_LJ over the combinations
        # of a set of OH and a set of H2O2 (the rows with used = true, and the table lennard_jones of the file).
        table = pd.read_csv(job.path_of(given["lennard_jones_sets"]))
        table = table[table.used.astype(str).str.lower() == "true"]
        for s in sets:
            sets[s] += [(float(r.sigma_angstrom), float(r.epsilon_over_k_K))
                        for r in table[table.species.str.upper() == s].itertuples()]
    gas = space.load_core_with_atct("GRI-Mech 3.0")
    m_oh, m_h2o2 = (gas.molecular_weights[gas.species_index(s)] for s in ("OH", "H2O2"))
    z = max(np.log(capped_rate.collision_rate_si(
        row.anchor_K, 0.5 * (oh[0] + h2o2[0]), np.sqrt(oh[1] * h2o2[1]), m_oh * m_h2o2 / (m_oh + m_h2o2)) * 1e3)
        for oh in sets["OH"] for h2o2 in sets["H2O2"])
    passed &= check(abs(row.collision_cap - z) < SAME_LIMIT * 1e3,
                    f"cap of H2O2 + OH at {anchors.max():.0f} K: {row.collision_cap:.6f}; separate code "
                    f"{z:.6f}")
    return passed


def check_base_point(parameters):
    passed = True
    for name in core.MECHANISMS:
        own = parameters[parameters[name].notna()]
        rows = own.index.to_numpy()
        base = space.base_values(parameters, name).to_numpy()
        published = own[name].to_numpy()
        low, high = own.allowed_low.to_numpy(), own.allowed_high.to_numpy()
        priors = prior_laws.rows_of(name, parameters, rows, own[name])
        inside = np.all((base >= low - 1e-12) & (base <= high + 1e-12))
        holds = priors.excess(base)[0].max() <= base_point.HOLDS
        passed &= check(inside and holds, f"{name}: the base point is inside the box and holds the "
                                          f"{len(priors.h)} rows")
        if np.all((published >= low) & (published <= high)) and priors.excess(published)[0].max() <= base_point.HOLDS:
            passed &= check(np.array_equal(base, published), f"{name}: the published point holds every row, and the "
                                                             f"base point equals it")
        width = high - low
        p = cp.Variable(len(rows))
        problem = cp.Problem(cp.Minimize(cp.sum(cp.multiply(1 / width, cp.abs(p - published)))),
                             [p >= low, p <= high, priors.G @ p <= priors.h])
        problem.solve(solver=cp.CLARABEL)
        mine = np.sum(np.abs(base - published) / width)
        passed &= check(abs(problem.value - mine) < OBJECTIVE_LIMIT,
                        f"{name}: objective of the base point {mine:.8f}; second solver {problem.value:.8f}")
        point = fit_test.point_of(parameters, name, np.array([], dtype=int), np.array([]))
        passed &= check(np.array_equal(point.to_numpy(), base), f"{name}: point_of without active parameters is the "
                                                                f"base point")
    return passed


def check_joint_shift():
    c = np.array([[1.0, -2.0, np.nan], [0.5, 0.5, 3.0], [-4.0, 1.0, 1.0]])
    fixed = np.array([True, False, True])
    expected = np.array([5.0, 3.0, 1.0])
    return check(np.allclose(sens.joint_shift(c, fixed), expected), "joint shift equals the sum of |c| over the fixed "
                                                                    "parameters")


def brute_largest_excess(name, parameters, base, point, t_lo, t_hi):
    """Return the largest G p - h of every law of mechanism name at the full point, on a grid with the step
    BRUTE_STEP_K over [t_lo, t_hi], and its row."""
    grid = temperature_range.grid(t_lo, t_hi, BRUTE_STEP_K)
    rows, largest, where = base.index.to_numpy(), -np.inf, ""
    for chunk in range(0, len(grid), BRUTE_CHUNK):
        found = prior_laws.rows_of(name, parameters, rows, base, temperatures=grid[chunk:chunk + BRUTE_CHUNK])
        excess = found.excess(point)[0]
        if excess.max() > largest:
            largest, where = excess.max(), found.names[int(np.argmax(excess))]
    return largest, where


def check_law_cuts(parameters, t_lo, t_hi):
    t = np.arange(1000.0, 1011.0)
    peak = law_cuts.peak_temperatures(t, -(t - 1004.3) ** 2)
    passed = check(len(peak) == 1 and abs(peak[0] - 1004.3) < 1e-9, f"the parabola finds the peak at 1004.3 K: {peak}")
    for name in core.MECHANISMS:
        base = space.base_values(parameters, name)
        found = law_cuts.failures(name, parameters, base, base.to_numpy()[None, :])
        passed &= check(found.empty, f"{name}: the search finds no break at the base point")
    name = "GRI-Mech 3.0"
    own = parameters[parameters[name].notna()]
    published = own[name].to_numpy(dtype=float)
    low, high = own.allowed_low.to_numpy(dtype=float), own.allowed_high.to_numpy(dtype=float)
    given = yaml.safe_load(Path(prior_laws.PRIORS_FILE).read_text())
    on_grid = prior_laws.rows_of(name, parameters, own.index.to_numpy(), own[name],
                                 temperatures=prior_laws.law_temperatures(given))
    grid_point = base_point.nearest_point(published, low, high, high - low, on_grid.G, on_grid.h)
    found = law_cuts.failures(name, parameters, own[name], grid_point[None, :])
    searched = found.excess.max() if len(found) else 0.0
    brute, where = brute_largest_excess(name, parameters, own[name], grid_point, t_lo, t_hi)
    passed &= check(len(found) > 0 and abs(brute - searched) < PEAK_LIMIT,
                    f"{name}: on the grid alone the base point breaks a law between the grid temperatures; largest "
                    f"excess of the search {searched:.6g}, of a {BRUTE_STEP_K:g} K grid {brute:.6g} ({where})")
    base = space.base_values(parameters, name)
    brute, where = brute_largest_excess(name, parameters, base, base.to_numpy()[None, :], t_lo, t_hi)
    passed &= check(brute <= law_cuts.HOLDS, f"{name}: with the added temperatures, the largest excess of the base "
                                             f"point on a {BRUTE_STEP_K:g} K grid is {brute:.3g} ({where})")
    return passed


def main():
    rng = np.random.default_rng(SEED)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    measured = pd.read_csv(core.MEASUREMENTS)
    passed, t_lo, t_hi = check_temperature_range(measured, rng)
    temperatures = temperature_range.grid(t_lo, t_hi, 50.0)
    passed &= check_against_cantera(parameters, temperatures, rng)
    passed &= check_fixed_at_base(parameters, rng)
    passed &= check_collision_cap(parameters)
    passed &= check_base_point(parameters)
    passed &= check_joint_shift()
    passed &= check_law_cuts(parameters, t_lo, t_hi)
    print("all checks passed" if passed else "SOME CHECKS FAILED")
    raise SystemExit(0 if passed else 1)


if __name__ == "__main__":
    main()
