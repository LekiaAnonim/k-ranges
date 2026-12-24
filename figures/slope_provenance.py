"""Draw the provenance of the network values of H + O2 <=> O + OH: which direct studies set the level of ln k and
which set the slope (the apparent activation energy) between the anchors.

The rate network of step 4 (minimal/rate_network.py) gives ln k at the anchors, x, with the covariance
Sigma = M^-1. For a combination q = c . x of the anchors, the share of block b in the variance of q is

    share_b = v^T (A_b^T C_b^-1 A_b / f_b^2) v / (c^T Sigma c),  v = Sigma c,

with A_b the anchor weights of the block, C_b its covariance and f_b its final uncertainty factor (the worst-offender
adjustment). The shares of the blocks and of the weak term add up to 1. With c a unit vector this is the provenance
of one anchor (the 'share' of rate_network.py); with c = f (e_b - e_a), f = R / (1/T_a - 1/T_b), it is the provenance
of the slope Ea between the anchors a and b, the quantity that the network slope rows of minimal/priors.py hold.

The figure has two panels with one row for each study of the rate:
  - left: the share of the study in the variance of Ea between 1437 and 2554 K, of Ea between 1000 and 1437 K and of
    ln k at 1437 K;
  - right: the temperature range of the values of the study, with the anchors as dashed lines, and the factor by which
    the network made the uncertainty of the study larger.

All numbers come from the rate network that minimal/priors.py solves from the study files (ReSpecTh and
data/rate_network.yaml); the study names come from the ReSpecTh files in data/respecth.
Run (from k_ranges, in the ratecamp environment): python -m figures.slope_provenance
It writes figures/h_o2_slope_provenance.pdf, .png and _caption.txt.
"""
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches  # noqa: E402
import matplotlib.transforms  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import ANNOT_PT, COLOURS, MM, OUTLINE_PT, check_figure, save, use_prosper_style  # noqa: E402

HERE = Path(__file__).resolve().parent
STUDIES = HERE.parent / "data" / "respecth"
KEY, KIND = "H + O2 <=> O + OH", "ln k"
FILE = "h_o2_slope_provenance"
GAS_CONSTANT_KCAL = 1.987204e-3
SIGMAS = 2.0
SHOWN_SHARE = 0.01                  # a study with a smaller share in each quantity is not drawn


def study_name(block):
    """Return 'first author year' of a block from the description of its first ReSpecTh file, or its source when
    the block has no ReSpecTh file."""
    for name in block.files:
        path = STUDIES / f"{name}.xml"
        if path.exists():
            text = path.read_text(errors="replace")
            found = re.search(r"<description>\s*([^,<]+),[^<]*?((?:19|20)\d\d)", text)
            if found:
                return f"{found.group(1).strip()} {found.group(2)}"
    return block.source


def quantities(network, anchors):
    """Return the three quantities of the figure: (label, colour, hatch, direction, value text) each."""
    index = network.index(KEY, KIND)
    chosen = []
    for low, high, colour, hatch in ((1, 2, COLOURS["black"], None), (0, 1, COLOURS["green"], "..")):
        factor = GAS_CONSTANT_KCAL / (1 / anchors[low] - 1 / anchors[high])
        c = np.zeros(len(network.value))
        c[index[high]], c[index[low]] = factor, -factor
        value, sigma = c @ network.value, np.sqrt(c @ network.covariance @ c)
        chosen.append((f"Ea, {anchors[low]:.0f}–{anchors[high]:.0f} K", colour, hatch, c,
                       f"{value:.2f} ± {SIGMAS * sigma:.2f} kcal/mol"))
    c = np.zeros(len(network.value))
    c[index[1]] = 1.0
    chosen.append((f"ln k at {anchors[1]:.0f} K", "white", "//", c,
                   f"{c @ network.value:.3f} ± {SIGMAS * np.sqrt(c @ network.covariance @ c):.3f}"))
    return chosen


def main():
    from minimal import priors                      # the rate network needs the job and Cantera
    network, anchors = priors.network_solution()
    chosen = quantities(network, anchors)
    from minimal import rate_network
    table = np.array([rate_network.shares_along(network, c)[0] for _, _, _, c, _ in chosen]).T
    weak = [rate_network.shares_along(network, c)[1] for _, _, _, c, _ in chosen]
    for column, (label, *_rest) in enumerate(chosen):
        total = table[:, column].sum() + weak[column]
        assert abs(total - 1) < 1e-8, f"the shares of {label} add up to {total}"
    rows = [i for i, b in enumerate(network.used)
            if (b.key, b.kind) == (KEY, KIND) and table[i].max() >= SHOWN_SHARE]
    rows.sort(key=lambda i: -table[i, 0])
    blocks = [network.used[i] for i in rows]
    names = [study_name(b) for b in blocks]

    use_prosper_style()
    # fixed margins: the constrained layout of the style moves the axes over the header and the anchor labels
    plt.rcParams["figure.constrained_layout.use"] = False
    figure, (bars, spans) = plt.subplots(1, 2, figsize=(180 * MM, 160 * MM), sharey=True,
                                         gridspec_kw={"width_ratios": [1.2, 1.0], "wspace": 0.10, "left": 0.24,
                                                      "right": 0.97, "top": 0.86, "bottom": 0.13})
    y = np.arange(len(rows))
    height = 0.27
    for column, (label, colour, hatch, _, _) in enumerate(chosen):
        bars.barh(y + (column - 1) * height, 100 * table[rows, column], height=height, color=colour,
                  edgecolor="black", lw=1.5, hatch=hatch, zorder=3)
    # the key, in the empty lower right part of the panel (the lower rows have small shares)
    for place, (label, colour, hatch, _, _) in enumerate(chosen):
        top = 0.30 - 0.085 * place
        bars.add_patch(matplotlib.patches.Rectangle((0.28, top - 0.025), 0.08, 0.05, transform=bars.transAxes,
                                                    facecolor=colour, edgecolor="black", lw=1.5, hatch=hatch,
                                                    zorder=5))
        bars.text(0.39, top, label, transform=bars.transAxes, va="center", fontsize=ANNOT_PT - 2,
                  fontweight="bold", color=COLOURS["black"] if colour == "white" else colour, zorder=5)
    bars.set_xlim(0, 70)
    bars.set_xticks([0, 20, 40, 60])
    bars.set_xlabel("Share (%)")
    bars.tick_params(axis="y", right=False)
    bars.set_yticks(y)
    bars.set_yticklabels([f"{name}\nn = {len(block.temperature)}" for name, block in zip(names, blocks)])

    spans.set_xlim(800, 3800)
    on_top = matplotlib.transforms.blended_transform_factory(spans.transData, spans.transAxes)
    for anchor, align in zip(anchors, ("right", "left", "center")):
        spans.axvline(anchor, color="black", ls="--", lw=2.4, zorder=1)
        spans.text(anchor, 1.015, f"{anchor:.0f}", transform=on_top, ha=align, va="bottom",
                   fontsize=ANNOT_PT - 2)
    for row, block in zip(y, blocks):
        low, high = block.temperature.min(), block.temperature.max()
        spans.plot([low, high], [row, row], color=COLOURS["blue"], lw=8, solid_capstyle="butt", zorder=3)
        factor = network.factor[network.used.index(block)]
        if factor > 1.0 + 1e-9:
            # to the right of the range when the label fits there, otherwise above the range
            right = high + 1300 < spans.get_xlim()[1]
            spans.text(high + 60 if right else (low + high) / 2, row if right else row - 0.22,
                       f"σ × {factor:.2f}", ha="left" if right else "center", va="center" if right else "bottom",
                       fontsize=ANNOT_PT - 2, fontweight="bold", color=COLOURS["vermilion"],
                       bbox=dict(facecolor="white", edgecolor="none", pad=0.3), zorder=4)
    spans.set_xticks([1000, 2000, 3000])
    spans.set_xlabel("Temperature (K)")
    spans.tick_params(axis="y", left=False, right=False)
    spans.set_ylim(len(rows) - 0.5, -0.6)

    figure.text(0.02, 0.975, "H + O$_2$ $\\rightarrow$ O + OH", ha="left", va="top", fontsize=20)

    for problem in check_figure(figure):
        print(problem)
    path = HERE / FILE
    save(figure, str(path))

    lines = [f"Provenance of the rate-network values of {KEY} (step 4, minimal/rate_network.py).",
             "Left: the share of each study in the variance of each network quantity; the shares of the studies and "
             "of the weak term add up to 1 for each quantity.",
             "Right: the temperature range of the values of each study, the number of values n and the factor by "
             "which the worst-offender adjustment made the uncertainty of the study larger. Dashed lines: the "
             "anchors (K).",
             "Network values (2 sigma): " + "; ".join(f"{label} = {text}" for label, _, _, _, text in chosen) + ".",
             f"Studies with less than {100 * SHOWN_SHARE:.0f} % in each quantity are not drawn: "
             f"{sum(1 for b in network.used if (b.key, b.kind) == (KEY, KIND)) - len(rows)}.",
             "Shares (%), in the order of the rows: " + "; ".join(
                 f"{name} ({block.source}): " + ", ".join(f"{100 * table[i, k]:.1f}" for k in range(len(chosen)))
                 for name, block, i in zip(names, blocks, rows)) + "."]
    (HERE / f"{FILE}_caption.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
