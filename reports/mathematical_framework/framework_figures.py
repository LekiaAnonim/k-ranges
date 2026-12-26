"""Draw the two schematic figures of the mathematical framework of the k ranges.

The figures are schematics. They show the ideas of the method in two parameters, and they have no data values.
  - allowed_box_and_feasible_set: the allowed box, the published points of three mechanisms, a feasible set F that is
    not convex, the start point, the low and the high corner of each parameter, and the verified range of p1.
  - one_walk_round: one round of the walk to the low corner of p1. It shows the trust square, the linear band of two
    measurements, the step of the linear program, the true edge of the feasible set, and the bisection that keeps the
    part of the step that fits.
run: python -I framework_figures.py   (writes figures/*.pdf and figures/*.png)
"""
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path.home() / ".claude/skills/prosper-plots/assets"))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle
from scipy.interpolate import splev, splprep

from prosper_style import ANNOT_PT, COLOURS, LABEL_PT, MM, OUTLINE_PT, check_figure, save, use_prosper_style

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "figures"
WIDTH_MM, HEIGHT_MM = 165, 118
WHITE_BOX = dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none")


def axis_arrows(ax, x_end, y_end, x_label, y_label):
    """Draw two axis arrows from the origin and write their labels."""
    for end in ((x_end, 0), (0, y_end)):
        ax.add_patch(FancyArrowPatch((0, 0), end, arrowstyle="-|>", mutation_scale=28, lw=2.2, color="black"))
    ax.text(x_end, -0.35, x_label, ha="right", va="top", fontsize=LABEL_PT)
    ax.text(-0.3, y_end, y_label, ha="right", va="top", fontsize=LABEL_PT)


def smooth_outline(points, count=400):
    """Return a closed smooth curve through the control points (a periodic spline)."""
    closed = np.vstack([points, points[:1]])
    tck, _ = splprep([closed[:, 0], closed[:, 1]], s=0, per=True)
    x, y = splev(np.linspace(0, 1, count), tck)
    return np.column_stack([x, y])


def allowed_box_and_feasible_set():
    """Draw the allowed box, F, the corners and the verified range of p1."""
    fig, ax = plt.subplots(figsize=(WIDTH_MM * MM, HEIGHT_MM * MM))
    lift = 1.1                                            # the box sits above the verified range and the p1 axis
    box = (1.0, 1.0 + lift, 9.0, 6.6 + lift)              # x0, y0, x1, y1 of the allowed box
    ax.add_patch(Rectangle(box[:2], box[2] - box[0], box[3] - box[1], fill=False, lw=OUTLINE_PT, ec="black",
                           zorder=3))
    ax.text(box[0], box[3] + 0.15, "allowed box", ha="left", va="bottom", fontsize=ANNOT_PT, fontweight="bold")
    # a feasible set that is not convex: a bent shape with a narrow middle, as in the sketch of the notes
    control = np.array([[2.4, 2.4], [3.6, 2.0], [5.0, 2.6], [6.4, 2.1], [7.6, 2.5], [7.9, 3.4], [6.8, 3.5],
                        [5.6, 3.6], [5.4, 4.6], [6.3, 5.3], [6.0, 5.9], [4.4, 5.8], [3.6, 5.2], [4.4, 4.5],
                        [4.2, 3.6], [3.0, 3.4]]) + [0.0, lift]
    outline = smooth_outline(control)
    ax.add_patch(Polygon(outline, closed=True, facecolor=COLOURS["sky"], edgecolor=COLOURS["blue"], lw=3.0,
                         alpha=0.9, zorder=2))
    ax.text(6.6, 2.75 + lift, "F", ha="center", va="center", fontsize=LABEL_PT + 4, fontweight="bold", zorder=4)
    # published points of three mechanisms; M1 and M3 are outside F
    published = {"M$_1$": (2.0, 5.6 + lift), "M$_2$": (5.25, 4.2 + lift), "M$_3$": (8.0, 5.4 + lift)}
    for label, (x, y) in published.items():
        ax.plot(x, y, "s", ms=12, mfc="white", mec="black", mew=2.5, zorder=5)
        ax.text(x + 0.25, y, label, ha="left", va="center", fontsize=ANNOT_PT, fontweight="bold", zorder=5)
    start = (4.9, 2.75 + lift)
    ax.plot(*start, marker="*", ms=26, mfc=COLOURS["orange"], mec="black", mew=1.8, zorder=6)
    ax.annotate("start point", start, (6.35, 1.3 + lift), fontsize=ANNOT_PT, fontweight="bold", ha="center",
                va="center", arrowprops=dict(arrowstyle="-", lw=2.2, color="black", shrinkB=12), zorder=6)
    # corners of F: the points with the lowest and the highest p1 and p2
    corners = {"low p$_1$": outline[np.argmin(outline[:, 0])], "high p$_1$": outline[np.argmax(outline[:, 0])],
               "low p$_2$": outline[np.argmin(outline[:, 1])], "high p$_2$": outline[np.argmax(outline[:, 1])]}
    offsets = {"low p$_1$": (-0.3, 0.6), "high p$_1$": (0.0, 0.6), "low p$_2$": (0.75, -0.5),
               "high p$_2$": (1.4, -0.15)}
    for label, (x, y) in corners.items():
        ax.plot(x, y, "o", ms=13, mfc=COLOURS["vermilion"], mec="black", mew=2, zorder=6)
        dx, dy = offsets[label]
        ax.text(x + dx, y + dy, label, ha="center", va="center", fontsize=ANNOT_PT, fontweight="bold",
                bbox=WHITE_BOX, zorder=6)
    # the verified range of p1, below the box, with drop lines from its two corners
    low, high = corners["low p$_1$"][0], corners["high p$_1$"][0]
    y_bar = 1.25
    for x, (_, y) in ((low, corners["low p$_1$"]), (high, corners["high p$_1$"])):
        ax.plot([x, x], [y_bar, y], ls=(0, (3, 2)), lw=2.2, color="black", zorder=1)
    ax.plot([low, high], [y_bar, y_bar], lw=OUTLINE_PT + 2, color=COLOURS["vermilion"], solid_capstyle="butt",
            zorder=4)
    ax.text((low + high) / 2, y_bar - 0.2, "verified range of p$_1$", ha="center", va="top", fontsize=ANNOT_PT,
            fontweight="bold")
    axis_arrows(ax, 10.2, 8.6, "p$_1$ = ln k$_1$ at one anchor", "p$_2$")
    ax.set_xlim(-0.9, 10.4)
    ax.set_ylim(-0.95, 8.7)
    ax.set_aspect("equal")
    ax.axis("off")
    return fig


EDGE_A_CURVATURE = 1.4


def edge_a(y):
    """Return p1 on the true edge of measurement A at p2 = y. A fits to the right of this curve."""
    return 4.0 + EDGE_A_CURVATURE * (y - 4.6) ** 2


def edge_b(x):
    """Return p2 on the true edge of measurement B at p1 = x. B fits above this curve."""
    return 1.2 + 0.1 * (x - 6.5) ** 2


def one_walk_round():
    """Draw one round of the walk to the low corner of p1."""
    fig, ax = plt.subplots(figsize=(WIDTH_MM * MM, HEIGHT_MM * MM))
    p, half, margin = np.array([6.5, 4.0]), 2.0, 0.2
    # the feasible set of the two measurements, shaded
    gx, gy = np.meshgrid(np.linspace(0, 10, 600), np.linspace(0, 7.4, 450))
    inside = (gx >= edge_a(gy)) & (gy >= edge_b(gx))
    ax.contourf(gx, gy, inside.astype(float), levels=[0.5, 1.5], colors=[COLOURS["sky"]], alpha=0.35, zorder=0)
    ax.text(7.6, 4.3, "F", ha="center", va="center", fontsize=LABEL_PT + 4, fontweight="bold")
    y = np.linspace(2.8, 6.4, 300)
    ax.plot(edge_a(y), y, color=COLOURS["blue"], lw=OUTLINE_PT, zorder=2)
    ax.text(8.75, 6.4, "edge of A", ha="left", va="center", fontsize=ANNOT_PT, fontweight="bold",
            color=COLOURS["blue"])
    x = np.linspace(3.0, 9.6, 300)
    ax.plot(x, edge_b(x), color=COLOURS["green"], lw=OUTLINE_PT, zorder=2)
    ax.text(6.5, 0.95, "edge of B", ha="center", va="top", fontsize=ANNOT_PT, fontweight="bold",
            color=COLOURS["green"])
    # the linear band of A at p: the tangent of the edge at the height of p, moved inside by the margin
    slope = 2 * EDGE_A_CURVATURE * (p[1] - 4.6)
    yy = np.array([3.0, 6.6])
    ax.plot(edge_a(p[1]) + margin + slope * (yy - p[1]), yy, color=COLOURS["blue"], lw=3.0, ls=(0, (3, 2)),
            zorder=2)
    ax.text(1.0, 6.75, "linear edge of A at p", ha="left", va="bottom", fontsize=ANNOT_PT, fontweight="bold",
            color=COLOURS["blue"])
    ax.add_patch(Rectangle(p - half, 2 * half, 2 * half, fill=False, lw=2.6, ls=(0, (5, 3)), ec="black", zorder=3))
    ax.text(p[0] + half - 0.1, p[1] - half + 0.1, "trust square", ha="right", va="bottom", fontsize=ANNOT_PT,
            fontweight="bold")
    # the step of the linear program: the lowest p1 in the square and in the band; here the top-left corner
    step_end = p + np.array([-half, half])
    # bisection on the line from p to p + s: the last point that fits is where the line meets the edge of A
    t = np.linspace(0, 1, 4001)
    line = p[None, :] + t[:, None] * (step_end - p)[None, :]
    last = line[np.flatnonzero(line[:, 0] >= edge_a(line[:, 1]))[-1]]
    # the kept part of the step (solid) and the rejected part (dashed, to p + s)
    ax.plot([p[0], last[0]], [p[1], last[1]], color="black", lw=3.5, zorder=5)
    ax.add_patch(FancyArrowPatch(last, step_end, arrowstyle="-|>", mutation_scale=20, lw=2.4, ls=(0, (2, 1.5)),
                                 color=COLOURS["vermilion"], shrinkA=6, shrinkB=9, zorder=5))
    ax.plot(*p, "o", ms=14, mfc="black", mec="black", zorder=6)
    ax.text(p[0] + 0.25, p[1] - 0.1, "p", ha="left", va="top", fontsize=ANNOT_PT + 2, fontweight="bold", zorder=6)
    ax.plot(*step_end, "o", ms=15, mfc="white", mec=COLOURS["vermilion"], mew=3.5, zorder=6)
    ax.text(step_end[0] - 0.3, step_end[1] + 0.05, "p + s\n(A misses)", ha="right", va="center",
            fontsize=ANNOT_PT, fontweight="bold", color=COLOURS["vermilion"], bbox=WHITE_BOX, zorder=6)
    ax.plot(*last, "D", ms=13, mfc=COLOURS["orange"], mec="black", mew=2, zorder=7)
    ax.annotate("new p: the last point\nthat fits (bisection)", last, (0.2, 3.4), fontsize=ANNOT_PT,
                fontweight="bold", ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=2.2, color="black", shrinkB=10), zorder=6)
    ax.text(0.2, 0.3, "p$_1$ →", ha="left", va="bottom", fontsize=LABEL_PT)
    ax.text(0.2, 1.1, "p$_2$ ↑", ha="left", va="bottom", fontsize=LABEL_PT)
    ax.set_xlim(0, 10.6)
    ax.set_ylim(0, 7.9)
    ax.set_aspect("equal")
    ax.axis("off")
    return fig


def main():
    use_prosper_style()
    for name, draw in (("allowed_box_and_feasible_set", allowed_box_and_feasible_set),
                       ("one_walk_round", one_walk_round)):
        fig = draw()
        for problem in check_figure(fig):
            print(f"{name}: {problem}")
        save(fig, OUT / name)
        plt.close(fig)


if __name__ == "__main__":
    main()
