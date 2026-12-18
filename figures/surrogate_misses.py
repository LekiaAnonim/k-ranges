"""Draw three figures that show why the quadratic surrogates of GRI-Mech 3.0 give no proven range.

1. surrogate_exclusion_lines: along three lines through the allowed box, the largest true |miss| / u of the 429
   group measurements, and the smallest value that the surrogate test allows, max_i (|q_i| - epsilon_i) / u_i. The
   surrogate test excludes a point only when this value is above 1. The true misses exclude a point when the
   largest |miss| / u is above 1.
2. surrogate_one_measurement: along the first line, the true miss / u of the measurement that excludes the far end
   of the line, its quadratic q / u, the band q +- epsilon, and the band |miss| <= u where it fits.
3. surrogate_epsilon_and_size: epsilon / u of the quadratics against the part of the allowed volume that they
   cover, for the allowed box (gate test 1), the pieces of gate test 3, the pieces of gate test 5, and the step 10
   region.

All numbers come from result files:
- results/minimal/gate_bound_tightening/samples.npz: the 642 samples of gate test 1, uniform in the allowed box;
- results/minimal/surrogate_miss/GRI-Mech_3.0_lines.npz: the lines (checks/surrogate_miss_lines.py);
- results/minimal/GRI-Mech_3.0_verified.csv: the verified ranges;
- results/minimal/gate_cut_boxes_new_part/GRI-Mech_3.0/pieces.csv and epsilon_per_cut.csv: gate test 3;
- results/minimal/gate_partition/GRI-Mech_3.0/state.pkl: gate test 5;
- results/minimal/GRI-Mech_3.0_region.npz: the step 10 region.

The quadratics of the allowed box are fitted here with minimal.proven_range.fitted_quadratics, which is the fit
that the gate tests use.

Run: python -m figures.surrogate_misses   (from k_ranges; writes figures/surrogate_*.pdf, .png and a caption file)
"""
import pickle
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import ANNOT_PT, COLOURS, CURVE_PT, MM, OUTLINE_PT, check_figure, save, use_prosper_style

from checks import gate_partition
from minimal import core, job, proven_range, walk_to_corners

MECHANISM = "GRI-Mech 3.0"
HERE = Path(__file__).resolve().parent
TRUTH = COLOURS["black"]
SURROGATE = COLOURS["vermilion"]
FITS = COLOURS["green"]
Y_TOP = 8.0              # the top of the axes of figure 1, in units of u
ACCEPTANCE_LIMIT = 0.3   # rule 5 of "How a surrogate is used": epsilon <= 0.3 u


class _PieceUnpickler(pickle.Unpickler):
    """Read state.pkl of gate test 5, which stores the Piece class of checks/gate_partition.py as __main__.Piece."""

    def find_class(self, module, name):
        if name == "Piece":
            return gate_partition.Piece
        return super().find_class(module, name)


def quadratic_values(c, b, A, w):
    """Return q_i(w) = c_i + b_i . w + w . A_i . w for each measurement i (columns) at each point w (rows)."""
    return c[None, :] + w @ b.T + np.einsum("pj,ijk,pk->pi", w, A, w)


def inverse(value):
    """Return 1 / value, with a large number in place of 1 / 0, for the top axis of figure 3."""
    value = np.asarray(value, dtype=float)
    return 1 / np.where(value == 0, 1e-300, value)


def geometric_edge(volume_fraction, n):
    """Return the edge of a cube with the same volume, as a fraction of the allowed width."""
    return volume_fraction ** (1.0 / n)


def full_box_quadratics(problem, out):
    """Return c, b, A, epsilon of the quadratics fitted on the 642 samples of gate test 1 (the allowed box)."""
    saved = np.load(out / "gate_bound_tightening" / "samples.npz")
    w = 2 * (saved["point"] - problem.low) / problem.width - 1
    assert np.all(np.abs(w) <= 1 + 1e-9)
    return proven_range.fitted_quadratics(w, saved["miss"], saved["held_back"].astype(bool))


def parameter_label(verified, row):
    """Return the axis title of a parameter row: the reaction and the quantity."""
    entry = verified[verified["parameter_row"] == row].iloc[0]
    return entry["key"].replace("<=>", "→"), entry["kind"]


def draw_exclusion_lines(problem, quadratics, lines, verified, stem):
    """Draw figure 1 and return the numbers of its caption."""
    c, b, A, epsilon = quadratics
    u = problem.u
    rows = list(problem.rows)
    count = len(lines["rows"])
    fig, axes = plt.subplots(count, 1, figsize=(180 * MM, 66 * MM * count + 30 * MM), sharey=True)
    facts = []
    for axis, row, side, base, base_misses, points, misses in zip(
            axes, lines["rows"], lines["sides"], lines["base"], lines["base_misses"], lines["points"],
            lines["misses"]):
        k = rows.index(int(row))
        x = points[:, k]
        w = 2 * (points - problem.low) / problem.width - 1
        q = quadratic_values(c, b, A, w)
        true_largest = np.nanmax(np.abs(misses) / u, axis=1)
        surrogate_smallest = np.max((np.abs(q) - epsilon) / u, axis=1)
        base_largest = float(np.nanmax(np.abs(base_misses) / u))
        assert np.all(true_largest <= Y_TOP) and np.all(surrogate_smallest <= Y_TOP)
        entry = verified[verified["parameter_row"] == int(row)].iloc[0]
        axis.axhspan(0, 1, color=FITS, alpha=0.18, lw=0, zorder=0)
        axis.axhline(1, color=FITS, lw=CURVE_PT, ls="--", zorder=1)
        axis.axvspan(entry["verified_low"], entry["verified_high"], color=TRUTH, alpha=0.12, lw=0, zorder=0)
        axis.plot(x, true_largest, color=TRUTH, lw=OUTLINE_PT, marker="o", ms=6, zorder=3)
        axis.plot(x, np.maximum(surrogate_smallest, 0.0), color=SURROGATE, lw=OUTLINE_PT, marker="s", ms=6,
                  zorder=4)
        axis.plot([base[k]], [base_largest], marker="*", ms=22, color=FITS, mec="black", mew=1.5, zorder=5)
        reaction, kind = parameter_label(verified, int(row))
        axis.set_xlim(problem.low[k], problem.high[k])
        axis.set_ylim(0, Y_TOP)
        axis.set_xlabel(f"{kind}, {reaction} (row {int(row)})")
        axis.set_yticks([0, 2, 4, 6, 8])
        excluded_truth = np.mean(true_largest > 1)
        excluded_surrogate = np.mean(surrogate_smallest > 1)
        right = true_largest[-1] < true_largest[0]
        axis.text(0.97 if right else 0.03, 0.93, f"excluded by the true misses: {excluded_truth:.0%}\n"
                  f"excluded by the surrogate test: {excluded_surrogate:.0%}", transform=axis.transAxes,
                  ha="right" if right else "left", va="top", fontsize=ANNOT_PT, fontweight="bold", zorder=6)
        facts.append({"row": int(row), "side": side, "points": len(x), "base_largest": base_largest,
                      "excluded_truth": excluded_truth, "excluded_surrogate": excluded_surrogate,
                      "true_largest_max": float(np.nanmax(true_largest)),
                      "surrogate_smallest_max": float(np.max(surrogate_smallest))})
    handles = [
        plt.Line2D([], [], color=TRUTH, lw=OUTLINE_PT, marker="o", ms=6, label="direct simulation"),
        plt.Line2D([], [], color=SURROGATE, lw=OUTLINE_PT, marker="s", ms=6,
                   label="surrogate test, max (|q| \u2212 \u03b5) / u"),
        plt.Line2D([], [], color=FITS, lw=CURVE_PT, ls="--", label="fits: largest |miss| \u2264 u"),
        plt.Line2D([], [], color=FITS, lw=0, marker="*", ms=20, mec="black", label="fitting point of the line"),
        matplotlib.patches.Patch(color=TRUTH, alpha=0.12, label="verified range"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False, fontsize=ANNOT_PT,
               bbox_to_anchor=(0.5, 1.0), handlelength=2.2, columnspacing=1.2)
    axes[count // 2].set_ylabel("largest |miss| / u")
    fig.tight_layout(rect=(0, 0, 1, 0.88))
    for problem_found in check_figure(fig):
        print("figure 1:", problem_found)
    save(fig, HERE / stem)
    plt.close(fig)
    return facts


def draw_one_measurement(problem, quadratics, lines, verified, stem):
    """Draw figure 2 for the first line and return the numbers of its caption."""
    c, b, A, epsilon = quadratics
    u = problem.u
    rows = list(problem.rows)
    row, points, misses = int(lines["rows"][0]), lines["points"][0], lines["misses"][0]
    k = rows.index(row)
    x = points[:, k]
    w = 2 * (points - problem.low) / problem.width - 1
    q = quadratic_values(c, b, A, w)
    relative = np.abs(misses) / u
    far = 0 if lines["sides"][0] == "low" else len(x) - 1
    i = int(np.nanargmax(relative[far]))
    fig, axis = plt.subplots(figsize=(180 * MM, 120 * MM))
    axis.fill_between(x, (q[:, i] - epsilon[i]) / u[i], (q[:, i] + epsilon[i]) / u[i], color=SURROGATE, alpha=0.18,
                      lw=0, hatch="//", edgecolor=SURROGATE, zorder=1)
    axis.axhspan(-1, 1, color=FITS, alpha=0.25, lw=0, zorder=0)
    axis.plot(x, q[:, i] / u[i], color=SURROGATE, lw=OUTLINE_PT, zorder=3)
    axis.plot(x, misses[:, i] / u[i], color=TRUTH, lw=OUTLINE_PT, marker="o", ms=7, zorder=4)
    entry = verified[verified["parameter_row"] == row].iloc[0]
    axis.axvline(entry[f"verified_{lines['sides'][0]}"], color=TRUTH, lw=CURVE_PT, ls=":", zorder=2)
    reaction, kind = parameter_label(verified, row)
    axis.set_xlim(problem.low[k], problem.high[k])
    axis.set_xlabel(f"{kind} of {reaction}, parameter row {row}")
    axis.set_ylabel(f"miss / u of measurement {i}")
    measurement = problem.measurements.iloc[i]
    label = f"{measurement.get('file', measurement.name)}" if hasattr(measurement, "get") else str(measurement.name)
    axis.text(0.98, 0.97, f"quadratic q / u\nband q ± ε, ε = {epsilon[i] / u[i]:.1f} u",
              color=SURROGATE, transform=axis.transAxes, ha="right", va="top", fontsize=ANNOT_PT,
              fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=2), zorder=6)
    axis.text(0.02, 0.97, "direct simulation", color=TRUTH, transform=axis.transAxes, ha="left", va="top",
              fontsize=ANNOT_PT, fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=2), zorder=6)
    axis.text(0.02, 0.03, "fits: |miss| ≤ u", color=FITS, transform=axis.transAxes, ha="left", va="bottom",
              fontsize=ANNOT_PT, fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=2), zorder=6)
    fig.tight_layout()
    for problem_found in check_figure(fig):
        print("figure 2:", problem_found)
    save(fig, HERE / stem)
    plt.close(fig)
    error = np.abs(q[:, i] - misses[:, i]) / u[i]
    return {"row": row, "measurement": i, "label": label, "epsilon_over_u": float(epsilon[i] / u[i]),
            "largest_error_on_line": float(np.nanmax(error)),
            "true_range": (float(np.nanmin(misses[:, i] / u[i])), float(np.nanmax(misses[:, i] / u[i])))}


def epsilon_against_size(problem, quadratics, out):
    """Return a table with one row per fitted box: source, volume fraction of the allowed box, the median and the
    10 % and 90 % quantiles of epsilon / u over its measurements."""
    u, width, n = problem.u, problem.width, len(problem.width)
    table = []

    def add(source, volume, ratio):
        ratio = ratio[np.isfinite(ratio)]
        table.append({"source": source, "volume": volume, "median": np.median(ratio),
                      "low": np.quantile(ratio, 0.1), "high": np.quantile(ratio, 0.9), "measurements": len(ratio)})

    add("allowed box (gate test 1)", 1.0, quadratics[3] / u)
    with open(out / "gate_partition" / "GRI-Mech_3.0" / "state.pkl", "rb") as handle:
        state = _PieceUnpickler(handle).load()
    third = [p for p in state["pieces"] if p.number < 100]
    outer_volume = np.prod((np.max([p.high for p in third], axis=0) - np.min([p.low for p in third], axis=0)) / width)
    pieces = pd.read_csv(out / "gate_cut_boxes_new_part" / "GRI-Mech_3.0" / "pieces.csv")
    volume_of = pieces.drop_duplicates("piece").set_index("piece")["volume_over_outer"] * outer_volume
    cuts = pd.read_csv(out / "gate_cut_boxes_new_part" / "GRI-Mech_3.0" / "epsilon_per_cut.csv")
    for number, group in cuts.groupby("piece"):
        if number in volume_of.index:
            add("pieces of gate test 3", float(volume_of[number]), group["piece_epsilon_over_u"].to_numpy())
    for number, group in cuts.groupby("half"):
        new_over_u = (group["new_epsilon"] / group["piece_epsilon"] * group["piece_epsilon_over_u"]).to_numpy()
        add("pieces of gate test 3", float(volume_of[number]), new_over_u)
    for piece in state["pieces"]:
        if piece.quadratics is not None:
            add("pieces of gate test 5", float(np.prod((piece.high - piece.low) / width)),
                piece.quadratics[3] / u[piece.measured])
    region = np.load(out / "GRI-Mech_3.0_region.npz")
    add("step 10 region", float(np.prod(2 * region["half"] / width)), region["epsilon"] / u)
    return pd.DataFrame(table), n


def draw_epsilon_and_size(table, n, stem):
    """Draw figure 3."""
    styles = {"allowed box (gate test 1)": (TRUTH, "o", 14),
              "pieces of gate test 5": (COLOURS["blue"], "D", 10),
              "pieces of gate test 3": (COLOURS["purple"], "^", 9),
              "step 10 region": (FITS, "s", 14)}
    fig, axis = plt.subplots(figsize=(180 * MM, 128 * MM))
    axis.axhspan(1e-4, ACCEPTANCE_LIMIT, color=FITS, alpha=0.15, lw=0, zorder=0)
    axis.axhline(ACCEPTANCE_LIMIT, color=FITS, lw=CURVE_PT, ls="--", zorder=1)
    axis.axhline(1, color=SURROGATE, lw=CURVE_PT, ls=":", zorder=1)
    for source, (colour, marker, size) in styles.items():
        part = table[table["source"] == source]
        axis.errorbar(part["volume"], part["median"], yerr=[part["median"] - part["low"], part["high"] - part["median"]],
                      fmt=marker, color=colour, ms=size, mec="black", mew=1.5, elinewidth=2, capsize=0, zorder=3,
                      alpha=0.9)
    axis.set_xscale("log")
    axis.set_yscale("log")
    axis.set_ylim(1e-4, 300)
    axis.set_xlim(1e-19, 10)
    ticks = [1e-18, 1e-15, 1e-12, 1e-9, 1e-6, 1e-3, 1]
    axis.set_xticks(ticks)
    axis.set_xticks([], minor=True)
    axis.set_xlabel("part of the allowed volume for one quadratic")
    axis.set_ylabel("ε / u (median, 10 % to 90 %)")
    top = axis.secondary_xaxis("top", functions=(inverse, inverse))
    top.set_xticks([1 / t for t in ticks])
    top.set_xticks([], minor=True)
    top.set_xlabel("pieces of this size that fill the allowed box")
    labels = {"allowed box (gate test 1)": (5.0, 30.0, "allowed box", "right"),
              "pieces of gate test 5": (0.5, 0.02, "gate test 5", "right"),
              "pieces of gate test 3": (3e-8, 6.0, "gate test 3", "center"),
              "step 10 region": (1e-16, 4e-3, "step 10 region", "left")}
    for source, (x, y, text, align) in labels.items():
        axis.text(x, y, text, color=styles[source][0], fontsize=ANNOT_PT, fontweight="bold", ha=align,
                  bbox=dict(facecolor="white", edgecolor="none", pad=2), zorder=6)
    axis.text(2e-19, ACCEPTANCE_LIMIT * 0.55, "acceptance limit 0.3 u", color=FITS, fontsize=ANNOT_PT,
              fontweight="bold", va="top", zorder=6)
    axis.text(2e-19, 1.3, "ε = u", color=SURROGATE, fontsize=ANNOT_PT, fontweight="bold", zorder=6)
    for value in table["volume"]:
        assert 1e-19 < value <= 1
    fig.tight_layout()
    for problem_found in check_figure(fig):
        print("figure 3:", problem_found)
    save(fig, HERE / stem)
    plt.close(fig)


def main():
    use_prosper_style()
    out = job.OUT
    problem, _ = walk_to_corners.group_problem(MECHANISM, out)
    stem = core.core_file(MECHANISM).stem
    verified = pd.read_csv(out / f"{stem}_verified.csv")
    quadratics = full_box_quadratics(problem, out)
    table, n = epsilon_against_size(problem, quadratics, out)
    draw_epsilon_and_size(table, n, "surrogate_epsilon_and_size")
    summary = table.groupby("source").agg(boxes=("volume", "size"), volume_low=("volume", "min"),
                                          volume_high=("volume", "max"), median_low=("median", "min"),
                                          median_high=("median", "max"))
    print(summary.to_string())
    lines_file = out / "surrogate_miss" / f"{stem}_lines.npz"
    if not lines_file.exists():
        print(f"{lines_file} does not exist; run python -m checks.surrogate_miss_lines first")
        return
    lines = np.load(lines_file)
    facts = draw_exclusion_lines(problem, quadratics, lines, verified, "surrogate_exclusion_lines")
    print(pd.DataFrame(facts).to_string(index=False))
    print(draw_one_measurement(problem, quadratics, lines, verified, "surrogate_one_measurement"))


if __name__ == "__main__":
    main()
