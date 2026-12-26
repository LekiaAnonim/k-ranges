"""The laws between the temperatures of the grid: the search for a break and the cutting-plane loop.

The laws of the priors (priors.py) are rows G p <= h at the temperatures of a grid (temperature_step_K of the priors
file). A point that satisfies every row can still break a law between two temperatures of the grid. In the laptop run
of 2026-12-26, the base point of GRI-Mech 3.0 put k of H2O2 + OH <=> H2O + HO2 on the collision limit at 2600 K and at
2610 K of the 10 K grid. Between these temperatures the rate was above the limit, by 4.6e-7 in ln k at 2601 K.

The search (failures). For each point and each law (one law is one rate term in one direction, at all temperatures):
  1. The code evaluates the law on a grid with the step SEARCH_STEP_K over [T_lo, T_hi], together with the
     temperatures that earlier rounds added.
  2. At each local maximum of the excess on this grid (a temperature where the excess is not smaller than at the
     two neighbouring temperatures), the parabola through the excess at the three temperatures gives the temperature
     of the peak between the two neighbours.
  3. The code evaluates every law exactly at the temperature of each peak.
A break is a row with an excess G p - h above HOLDS at a temperature of item 1 or item 3. The error of the parabola is
about the third derivative of the excess times the cube of the step; the curves of ln k are smooth on the scale of
1 K, thus the peak of item 3 is the largest excess between the grid temperatures to well below HOLDS.

The search takes every parameter of the mechanism as a column, with the parameters that are not active at their base
values. Thus every row depends on a column, and the search covers the rows without an active parameter too.

The loop is the exchange method of semi-infinite programming (R. Hettich and K. O. Kortanek, SIAM Review 35 (1993)
380-429). A step finds its points with the rows of the laws on the grid and on the added temperatures. Then it
searches its points for a break. For each law that breaks at a point, the temperature of its largest excess goes to
the file of the mechanism (priors.added_file), and from then on every law of the mechanism also holds at this temperature (priors.law_temperatures).
Then the step finds its points again. It stops when the search finds no break. After MOST_ROUNDS rounds with a break,
it stops the run. These steps use the loop:
  - the base point (base_point.base_table);
  - the start point of the group (main.find_largest_group);
  - the corners of the walks (main.repaired_corners);
  - step 9 reports the search at the verified points (main.check_laws_between_grid).
Step 10 does not need the loop. The proven range is an outer bound of the points that satisfy the rows, and a set
with fewer rows is larger; thus the bound holds for the points that satisfy the laws at every temperature too.

The loop is off when the priors file gives a list of temperatures (temperatures_K) and not a grid, because then the
laws hold only at the temperatures of the list.
"""
import numpy as np
import pandas as pd

from minimal import priors as prior_laws

SEARCH_STEP_K = 1.0     # the step of the grid of the search
HOLDS = 1e-9            # the largest excess G p - h of a row that counts as holding (as base_point.HOLDS)
MOST_ROUNDS = 10        # the largest number of rounds of the loop with a break
COLUMNS = ["point", "law", "row", "temperature_K", "excess"]


def full_points(problem, points):
    """Return the points with a value for every parameter of the mechanism (the columns are the rows of
    problem.base_values): the base values, with the active parameters from points (one row for each point)."""
    points = np.atleast_2d(points)
    full = np.tile(problem.base_values.to_numpy(dtype=float), (len(points), 1))
    full[:, problem.base_values.index.get_indexer(problem.rows)] = points
    return full


def peak_temperatures(temperatures, excess):
    """Return the temperature of each peak of the excess of one law between grid temperatures (item 2 of the module
    docstring). temperatures is sorted. The parabola through the three points around a local maximum is
    y = y1 + b u + a u^2 with u = T - T1. A peak with a >= 0 (no maximum between the neighbours) gives no temperature."""
    t, e = np.asarray(temperatures), np.asarray(excess)
    found = []
    for j in np.flatnonzero((e[1:-1] >= e[:-2]) & (e[1:-1] >= e[2:])) + 1:
        u0, u2 = t[j - 1] - t[j], t[j + 1] - t[j]
        d0, d2 = e[j - 1] - e[j], e[j + 1] - e[j]
        a = (d0 / u0 - d2 / u2) / (u0 - u2)
        if a >= 0:
            continue
        b = d0 / u0 - a * u0
        found.append(t[j] + float(np.clip(-b / (2 * a), u0, u2)))
    return found


def failures(name, parameters, base_values, points):
    """Return the breaks of the laws at points (one row for each point, one column for each row of base_values) as a
    table with the columns COLUMNS: the point, the law, the name of the row, the temperature and the excess (module
    docstring). Return an empty table when the job uses no priors or the priors file has no grid."""
    if not prior_laws.USE_PRIORS or not prior_laws.uses_grid():
        return pd.DataFrame(columns=COLUMNS)
    points = np.atleast_2d(points)
    rows = base_values.index.to_numpy()
    on_grid = prior_laws.rows_of(name, parameters, rows, base_values, temperature_step=SEARCH_STEP_K)
    if on_grid.fixed_rows:
        raise RuntimeError(f"{name}: {len(on_grid.fixed_rows)} rows of the laws have no parameter, for example "
                           f"{on_grid.fixed_rows[0][0]}")
    laws, temperatures = np.array(on_grid.laws), on_grid.temperatures
    groups = []
    for law in np.unique(laws[~np.isnan(temperatures)]):
        index = np.flatnonzero(laws == law)
        groups.append(index[np.argsort(temperatures[index])])
    excess = on_grid.excess(points)
    found = []
    for i, point in enumerate(points):
        for r in np.flatnonzero(excess[i] > HOLDS):
            found.append((i, laws[r], on_grid.names[r], temperatures[r], excess[i, r]))
        peaks = sorted({t for index in groups for t in peak_temperatures(temperatures[index], excess[i, index])})
        if not peaks:
            continue
        at_peaks = prior_laws.rows_of(name, parameters, rows, base_values, temperatures=peaks)
        peak_excess = at_peaks.excess(point)[0]
        for r in np.flatnonzero(peak_excess > HOLDS):
            found.append((i, at_peaks.laws[r], at_peaks.names[r], at_peaks.temperatures[r], peak_excess[r]))
    return pd.DataFrame(found, columns=COLUMNS)


def failures_at(problem, points):
    """Return the breaks of the laws at points of a problem (problem.Problem; one row of active parameters for each
    point), with the other parameters at their base values."""
    return failures(problem.name, problem.parameters, problem.base_values, full_points(problem, points))


def add(name, found, found_at):
    """Add the temperatures of the breaks found (a table of failures) to priors.added_file(name): for each law that breaks
    at a point, the temperature of its largest excess. found_at says which step found the break. Return the
    temperatures that were added."""
    largest = found.loc[found.groupby(["point", "law"]).excess.idxmax()]
    largest = largest.drop_duplicates("temperature_K")
    table = pd.DataFrame({"mechanism": name, "temperature_K": largest.temperature_K.to_numpy(),
                          "law": largest.law.to_numpy(), "excess": largest.excess.to_numpy(), "found_at": found_at})
    path = prior_laws.added_file(name)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        table = pd.concat([pd.read_csv(path), table], ignore_index=True)
    table.to_csv(path, index=False, float_format="%.17g")
    return largest.temperature_K.to_numpy()


def renewed(problem):
    """Make the problem build its rows of the priors again at the next use, with the added temperatures."""
    problem.__dict__.pop("prior_rows", None)


def described(name, found, added):
    """Return one line of text on the breaks found and the temperatures added."""
    worst = found.loc[found.excess.idxmax()]
    return (f"{name}: {found.law.nunique()} laws break between the grid temperatures at {found.point.nunique()} "
            f"points; largest excess {worst.excess:.3g} ({worst.row}); the laws now also hold at "
            f"{', '.join(f'{t:.3f}' for t in sorted(added))} K")
