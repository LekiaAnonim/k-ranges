"""Draws the middle of the group for Burke H2 in the hand-worked example: the step after the last round of the walk of
step 8a, where the start point moves from a corner of the group to its middle.

The walk is the one of hand_example_numbers.py (start_point.largest_group in each round, direct simulation of each
point, the keep and stop rules of start_point.search), replayed from the direct simulations that the deck keeps in
hand_example/simulations.json. At the last point of the walk, S comes from forward differences (as in
start_point.py), and the linear model gives the strip of each measurement:
  |miss_i + S_i . step| <= u_i.
The middle maximises t with |miss_i + S_i . step| <= u_i (1 - t) for each measurement of the group, inside the last
trust square cut to the allowed box (start_point.middle_of_group). The figure shows the strips (solid), the strips
made narrower by the factor 1 - t (dotted), the set where the group fits in the linear model (grey), the wall of the
allowed box, the last point of the walk and the middle. The script stops with an error if a measurement of the group
does not fit at the middle in direct simulation.
It writes hand_example/fig_middle_burke.pdf and .png and prints the numbers for the slide.
usage (from k_ranges): PYTHONPATH=.:deck python deck/fig_middle_burke.py
"""
import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                                       # noqa: E402

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import (ANNOT_PT, COLOURS, LABEL_PT, MM, OUTLINE_PT, check_figure,  # noqa: E402
                           save, use_prosper_style)

from minimal import core  # noqa: E402
from minimal import fit_test  # noqa: E402
import hand_example_numbers as hand                                                   # noqa: E402
from minimal import parameter_space as space  # noqa: E402
from minimal import sensitivities as sens  # noqa: E402
from standard import start_point  # noqa: E402

NAME = "Burke H2"
LABELS = "ABC"
OUT = hand.OUT / "fig_middle_burke"
VIEW_PAD = 0.035                    # the view ends this far (in a and b) outside the set where the group fits
WALL_PAD = 0.012                    # the view ends this far left of the wall a = lowest allowed value
MIDDLE_LABEL_AT = (0.62, 0.24)      # the label of the middle, in axes fractions (an empty part of the view)


def example(name=NAME):
    """Return, for a mechanism (default Burke H2), the misses at the published point, S of step 7, u, ln tau_meas, the allowed box about the published
    point, and the direct simulations of the deck."""
    measurements = pd.read_csv(core.MEASUREMENTS)
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    rows = list(hand.MEASUREMENTS.values())
    u = measurements.uncertainty_2sigma.to_numpy()[rows]
    ln_measured = np.log(measurements.delay_s.to_numpy()[rows])
    data = np.load(sens.OUT / f"{core.core_file(name).stem}.npz")
    position = {row: j for j, row in enumerate(data["parameter_rows"])}
    S = data["central"][[position[hand.ROWS["a"]], position[hand.ROWS["b"]]]][:, rows].T
    columns = [hand.ROWS["a"], hand.ROWS["b"]]
    published = parameters.loc[columns, name].to_numpy()
    low = parameters.loc[columns, "allowed_low"].to_numpy() - published
    high = parameters.loc[columns, "allowed_high"].to_numpy() - published
    return S, u, ln_measured, low, high, hand.Simulations(parameters, measurements)


def walk(S, u, ln_measured, low, high, runs):
    """Replay the walk of step 8a and return the last point, its misses, S there (forward differences) and the last
    radius."""
    def forward(values, base):
        h = sens.STEP_LN
        return np.column_stack([(runs.ln_tau(NAME, values + h * np.eye(2)[j]) - base) / h for j in range(2)])

    values = np.zeros(2)
    current = runs.ln_tau(NAME, values) - ln_measured
    count, total = int((np.abs(current) <= u).sum()), fit_test.excess(current, u)
    radius = start_point.FIRST_RADIUS
    for round_number in range(1, start_point.MOST_ROUNDS + 1):
        if count == len(u):
            break
        if round_number > 1:
            S = forward(values, current + ln_measured)
        kept = False
        while radius >= start_point.SMALLEST_RADIUS:
            step, _, predicted, _ = start_point.largest_group(current, S, u, low - values, high - values, radius)
            trial = values + step
            trial_misses = runs.ln_tau(NAME, trial) - ln_measured
            trial_count, trial_total = int((np.abs(trial_misses) <= u).sum()), fit_test.excess(trial_misses, u)
            kept = trial_count > count or (trial_count == count and trial_total < total)
            if kept:
                radius = min(start_point.LARGEST_RADIUS, 2 * radius) if trial_count >= predicted else radius
                break
            radius /= 2
        if not kept:
            break
        small = trial_count == count and (total - trial_total) < start_point.STOP_CHANGE * total
        values, current, count, total = trial, trial_misses, trial_count, trial_total
        if small:
            break
    return values, current, forward(values, current + ln_measured), radius


def edge_line(ax, S_row, target, xs, **style):
    """Draw the line S_a a + S_b b = target over the a values xs."""
    ax.plot(xs, (target - S_row[0] * xs) / S_row[1], **style)


def main():
    S0, u, ln_measured, low, high, runs = example()
    last, miss, S, radius = walk(S0, u, ln_measured, low, high, runs)
    group = np.abs(miss) <= u
    window_low, window_high = np.maximum(low - last, -radius), np.minimum(high - last, radius)
    step, t = start_point.middle_of_group(miss[group], S[group], u[group], window_low, window_high)
    middle = last + step
    linear_middle = (miss + S @ step) / u
    direct_middle = (runs.ln_tau(NAME, middle) - ln_measured) / u
    if not np.all(np.abs(direct_middle[group]) <= 1):
        raise RuntimeError("a measurement of the group does not fit at the middle in direct simulation")

    rows = np.nonzero(group)[0]
    # in absolute (a, b): |miss_i + S_i . (x - last)| <= factor u_i
    polygon = hand.polygon_of(hand.halfplanes_about(last, miss, S, u, rows),
                              np.maximum(low, last + window_low), np.minimum(high, last + window_high))
    view_low, view_high = polygon.min(axis=0) - VIEW_PAD, polygon.max(axis=0) + VIEW_PAD
    view_low[0] = max(view_low[0], low[0] - WALL_PAD)

    use_prosper_style()
    fig, ax = plt.subplots(figsize=(200 * MM, 175 * MM))
    ax.fill(polygon[:, 0], polygon[:, 1], color="#D9D9D9", lw=0, zorder=1)
    xs = np.linspace(view_low[0] - 0.1, view_high[0] + 0.1, 200)
    for i in rows:
        colour = hand.COLOUR[LABELS[i]]
        for edge in (-1, 1):
            # S_i . x = edge factor u_i - miss_i + S_i . last
            edge_line(ax, S[i], edge * u[i] - miss[i] + S[i] @ last, xs, color=colour, lw=OUTLINE_PT, zorder=2)
            edge_line(ax, S[i], edge * (1 - t) * u[i] - miss[i] + S[i] @ last, xs, color=colour, lw=3, ls=":",
                      zorder=2)
    ax.axvline(low[0], color=COLOURS["black"], lw=8, zorder=3)
    ax.plot(*last, "o", ms=17, mfc="white", mec=COLOURS["black"], mew=3.5, zorder=6)
    ax.plot(*middle, "D", ms=15, color=COLOURS["black"], zorder=6)
    ax.annotate("", xy=middle, xytext=last, arrowprops=dict(arrowstyle="-|>", color=COLOURS["black"], lw=3.5,
                                                            mutation_scale=26, shrinkA=11, shrinkB=10), zorder=5)
    word = lambda values: ", ".join(f"{l} {v:+.2f}" for l, v in zip(LABELS, values)).replace("-", "−")
    ax.text(last[0] + 0.012, last[1] - 0.004, f"last point of the walk\n{word(miss / u)} u",
            ha="left", va="top", fontsize=ANNOT_PT, fontweight="bold", color=COLOURS["black"],
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9), zorder=7)
    ax.annotate(f"middle, t = {t:.3f}\ndirect: {word(direct_middle)} u", xy=middle, xytext=MIDDLE_LABEL_AT,
                textcoords="axes fraction", ha="center", va="center", fontsize=ANNOT_PT, fontweight="bold",
                color=COLOURS["black"], bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none"), zorder=7,
                arrowprops=dict(arrowstyle="-|>", color=COLOURS["black"], lw=2.5, mutation_scale=20, shrinkB=12))
    ax.set_xlim(view_low[0], view_high[0])
    ax.set_ylim(view_low[1], view_high[1])
    ax.set_xlabel("a = change of ln k0(Ar)", fontsize=LABEL_PT)
    ax.set_ylabel("b = change of ln k", fontsize=LABEL_PT)
    handles = ([plt.Line2D([], [], color=hand.COLOUR[l], lw=OUTLINE_PT, label=f"{l}: edges of its strip")
                for l in LABELS]
               + [plt.Line2D([], [], color=COLOURS["black"], lw=3, ls=":", label="edges at (1 − t) u"),
                  plt.Line2D([], [], color=COLOURS["black"], lw=8, label="wall of the allowed box"),
                  matplotlib.patches.Patch(color="#D9D9D9", label="A, B and C fit (linear)")])
    ax.legend(handles=handles, loc="upper center", ncol=2, frameon=False, fontsize=ANNOT_PT,
              bbox_to_anchor=(0.5, -0.13))
    for problem in check_figure(fig):
        print(problem)
    save(fig, str(OUT))
    plt.close(fig)
    (hand.OUT / "middle_burke.json").write_text(json.dumps({
        "last": last.tolist(), "last_miss_u": (miss / u).tolist(), "radius": radius, "t": t,
        "middle": middle.tolist(), "middle_linear_u": linear_middle.tolist(),
        "middle_direct_u": direct_middle.tolist()}, indent=1))
    print(f"last point ({last[0]:.4f}, {last[1]:.4f}); misses/u {np.round(miss / u, 4)}; radius {radius}")
    print(f"S at the last point {np.round(S, 3).tolist()}")
    print(f"middle ({middle[0]:.4f}, {middle[1]:.4f}); t = {t:.4f}; linear misses/u {np.round(linear_middle, 3)}; "
          f"direct misses/u {np.round(direct_middle, 3)}")
    print(f"corners of the set: {np.round(polygon, 4).tolist()}")
    print(f"written {OUT}.pdf and .png")


if __name__ == "__main__":
    main()
