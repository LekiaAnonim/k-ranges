"""Step 9.2: widen the allowed ranges until the data define the ends of the verified ranges.

Step 4 gives each parameter an allowed range by our rule (published values -+ ln 2, F_cent -+ 0.2), by Nagy et al.
2015, or by the rate network. Step 9 marks each end of a verified range that is at the allowed limit of its parameter
(verified_range.mark_allowed_limits). Such an end comes from the allowed range, not from the measurements. This step
moves these limits outward and lets the walks go further, until each end is inside its allowed range or at a cap:

  1. Screen. An end that is at its own allowed limit gets a wider limit on that side, if the limit can move: a limit
     at its cap or a limit from the rate network stays.
  2. Widen. The first widening of a side moves its limit by FIRST_STEP_LN (F_cent: FIRST_STEP_FCENT). When the end
     follows the limit again (it is at the new limit after the walks), the next step is STEP_GROWTH times the step
     before: the end grew as far as the limit let it, thus the data did not stop it inside the step. When the end
     stops inside the new limit, the data define it, and that side does not widen again (unless a later widening of
     another parameter moves the end to the limit again).
  3. Cap. A limit of ln k, ln k0 or a collider ratio moves at most MOST_LN beyond its step-4 value. A limit of F_cent
     stays inside the fcent_limits of the job. An end at its cap is reported: the data do not bound that side within
     the cap.
  4. Walk again. A walk continues when the farthest known point on its side has some parameter at a limit that moved
     since that point was found (continuation_after_widening). This includes the walk of the end itself and the walks
     whose corner a widened parameter held. Each continued walk can do MOST_ROUNDS new rounds.
Then step 9 runs again, and the loop goes back to 1. It stops when no end can widen, or after MOST_WIDENINGS widenings.

The group of measurements (step 8.1) stays as it is: it was found inside the step-4 allowed ranges. With wider ranges,
more measurements could fit at one point; this step does not look for them.

The allowed limits of each mechanism go to <out>/<mechanism>_allowed.csv. Steps 8.2, 9 and 10 read the limits from
this file when it exists (walk_to_corners.group_problem), and parameters.csv keeps the step-4 limits. Each widening
adds rows to <out>/<mechanism>_widenings.csv.
"""
import numpy as np
import pandas as pd

from minimal import job

WIDEN_ALLOWED = bool(job.setting("widen", "widen_allowed"))
FIRST_STEP_LN = float(job.setting("widen", "first_step_ln"))
FIRST_STEP_FCENT = float(job.setting("widen", "first_step_fcent"))
STEP_GROWTH = float(job.setting("widen", "step_growth"))
MOST_LN = float(job.setting("widen", "most_ln"))
MOST_WIDENINGS = int(job.setting("widen", "most_widenings"))
FCENT_LIMITS = tuple(float(v) for v in job.setting("parameters", "fcent_limits"))
SAME = 1e-9                                          # two limits closer than this (in their units) are the same

SIDES = ("low", "high")


def allowed_path(out, stem):
    return out / f"{stem}_allowed.csv"


def caps(parameters, rows):
    """Return the lowest and the highest limit that each parameter (rows of parameters.csv) can get."""
    is_fcent = (parameters.kind[rows] == "F_cent").to_numpy()
    low = np.where(is_fcent, FCENT_LIMITS[0], parameters.allowed_low[rows].to_numpy() - MOST_LN)
    high = np.where(is_fcent, FCENT_LIMITS[1], parameters.allowed_high[rows].to_numpy() + MOST_LN)
    return low, high


def first_table(parameters, rows):
    """Return the table of the allowed limits before a widening: the step-4 limits of the active parameters. The
    status of a side is 'network' when the rate network set it (it never widens), 'cap' when it is already at its cap,
    and 'step 4' otherwise."""
    cap_low, cap_high = caps(parameters, rows)
    table = pd.DataFrame({"parameter_row": rows, "key": parameters.key[rows].to_numpy(),
                          "kind": parameters.kind[rows].to_numpy(),
                          "step4_low": parameters.allowed_low[rows].to_numpy(),
                          "step4_high": parameters.allowed_high[rows].to_numpy(), "cap_low": cap_low,
                          "cap_high": cap_high})
    for side in SIDES:
        table[f"allowed_{side}"] = table[f"step4_{side}"]
        made_by = (parameters[f"{side}_from"][rows].to_numpy() if f"{side}_from" in parameters
                   else np.full(len(rows), "rule"))
        at_cap = np.abs(table[f"step4_{side}"] - table[f"cap_{side}"]) <= SAME
        table[f"{side}_status"] = np.where(made_by == "network", "network", np.where(at_cap, "cap", "step 4"))
        table[f"{side}_step"] = 0.0                  # the last step of this side; 0 before its first widening
        table[f"{side}_widenings"] = 0
    table["widenings"] = 0                           # the widenings of the whole table (the loop count)
    return table


def apply(problem, table):
    """Set the allowed limits of the problem from the table (the rows must be the same)."""
    if not np.array_equal(table.parameter_row.to_numpy(), np.asarray(problem.rows)):
        raise ValueError("the allowed-limit file has other parameter rows than the group")
    problem.low = table.allowed_low.to_numpy(dtype=float)
    problem.high = table.allowed_high.to_numpy(dtype=float)
    problem.width = problem.high - problem.low


def widened(table, verified):
    """Return the new table and the list of changes (one dictionary for each side that widens), from the table of
    the limits and the verified table of step 9 with its column at_allowed_limit. A side widens when its end is at
    its limit and its status is not 'cap' or 'network'."""
    table = table.copy()
    changes = []
    for i in range(len(table)):
        held = verified.at_allowed_limit[i]
        for direction, side in ((-1, "low"), (1, "high")):
            if held not in (side, "both") or table.loc[i, f"{side}_status"] in ("cap", "network"):
                continue
            first = FIRST_STEP_FCENT if table.kind[i] == "F_cent" else FIRST_STEP_LN
            last = float(table.loc[i, f"{side}_step"])
            step = first if last == 0 else STEP_GROWTH * last         # the end followed the limit: a larger step
            old = float(table.loc[i, f"allowed_{side}"])
            cap = float(table.loc[i, f"cap_{side}"])
            new = max(old - step, cap) if side == "low" else min(old + step, cap)
            table.loc[i, f"allowed_{side}"] = new
            table.loc[i, f"{side}_step"] = step
            table.loc[i, f"{side}_widenings"] += 1
            table.loc[i, f"{side}_status"] = "cap" if abs(new - cap) <= SAME else "widened"
            changes.append({"parameter_row": int(table.parameter_row[i]), "key": table.key[i],
                            "kind": table.kind[i], "side": side, "end": float(verified[f"verified_{side}"][i]),
                            "old_limit": old, "new_limit": new, "step": abs(new - old),
                            "status": table.loc[i, f"{side}_status"]})
    if changes:
        table["widenings"] += 1
    return table, changes


def moved_limits(point, found_low, found_high, low, high, tolerance):
    """Return the indices of the parameters that are at a limit in point (within tolerance of the width of the limits
    under which the point was found) when that limit has moved outward since."""
    width = found_high - found_low
    at_low = (np.abs(point - found_low) <= tolerance * width) & (low < found_low - SAME)
    at_high = (np.abs(found_high - point) <= tolerance * width) & (high > found_high + SAME)
    return np.flatnonzero(at_low | at_high)


def continuation_after_widening(problem, k, sign, known, found_low, found_high, tolerance):
    """Return the row of known where the walk of parameter k on one side continues after a widening, and the reason,
    or None and the reason. known has the known points of F, and found_low, found_high (one row per known point) the
    allowed limits under which each point was found. The walk continues from the farthest known point on its side
    when that point has some parameter at a limit that moved since, and p_k is not at its own limit now. sign 1 is the
    low side, and sign -1 is the high side."""
    far = int(np.argmin(sign * known[:, k]))
    limit = problem.low[k] if sign == 1 else problem.high[k]
    if abs(known[far, k] - limit) <= tolerance * problem.width[k]:
        return None, "the farthest known point is at the allowed limit (its cap or the network)"
    moved = moved_limits(known[far], found_low[far], found_high[far], problem.low, problem.high, tolerance)
    if not len(moved):
        return None, "no limit at the farthest known point moved"
    names = ", ".join(f"row {problem.rows[j]}" for j in moved)
    return far, f"the allowed limits of {names} moved since known point {far} was found"


def summary(table):
    """Return the count of the sides of each status, as one line of text."""
    status = pd.concat([table.low_status, table.high_status]).value_counts()
    return ", ".join(f"{count} {name}" for name, count in status.items())
