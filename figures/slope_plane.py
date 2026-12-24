"""Draw the plane of two anchors of one rate of GRI-Mech 3.0: ln k at a lower and at a higher anchor temperature.

The feasible set F is the set of points of the 17 active parameters where every measurement of the group fits,
|miss_i| <= u_i. Its shadow on this plane is the set of pairs (ln k at the lower anchor, ln k at the higher anchor) for
which some values of the other 15 parameters make the whole group fit. A line of constant activation energy in this
plane is ln k(T_high) - ln k(T_low) = Ea (1/T_low - 1/T_high) / R, a line of slope 1.

Each figure has:
  - every simulated point that fits the group (the walk files of steps 8.2 and 9.2 and the files of the slope walks
    of minimal/direction_walk.py that exist). These points are in F by direct simulation;
  - the verified points of step 9 (the start point and the corners of the walks);
  - the shadow of F in the linear model at the start point of the walks: for each direction in the plane, a linear
    program finds the farthest point with |miss + S s| <= u and the point in the allowed box, where S are the slopes
    at the start point (central differences, start.npz). The linear model misses the real corners by up to 0.6 u
    (PLAN.md), thus this outline is a model and not a bound;
  - the lines of constant Ea, and the own points of the three mechanisms;
  - the allowed box of the two parameters after step 9.2;
  - for a rate that the rate network covers at both anchors (network: True): the 2 sigma ellipse of the network
    values at the two anchors and the band of the network slope, Ea within 2 sigma (minimal/priors.py, the network
    slopes). The network uses the direct and theory studies of step 4 (ReSpecTh and data/rate_network.yaml).

All numbers come from result files in results/minimal_widen and results/parameters/parameters.csv, and from the rate
network that minimal/priors.py solves from the study files.
Run (from k_ranges, in the ratecamp environment): python -m figures.slope_plane [name ...]
It writes figures/<file>_GRI-Mech_3_0.pdf, .png and _caption.txt for each plane of PLANES.
"""
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.optimize import linprog  # noqa: E402

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
from prosper_style import ANNOT_PT, COLOURS, CURVE_PT, MM, OUTLINE_PT, check_figure, save, use_prosper_style  # noqa: E402,E501

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"
OUT = RESULTS / "minimal_widen"
STEM = "GRI-Mech_3.0"
GAS_CONSTANT_KCAL = 1.987204e-3
DIRECTIONS = 720                          # directions of the linear-program sweep
SIGMAS = 2.0                              # the network ellipse and band
MECHANISMS = {"GRI-Mech 3.0": "s", "Burke H2": "D", "Glarborg 2018": "^"}

# Each plane: the rate, the parameter rows of its two anchors, the slope walks to draw, the Ea lines, the label places
# of the own points (offset in units of ln k) and the place of the label of the walk end. limits, when given, are the
# axes ((x low, x high), (y low, y high)); otherwise the axes are the allowed box with pad on each side. With
# labels_at: place, the own labels are at the given (x, y) and not at an offset from the marker. global names the
# result file of minimal/global_start.py to draw, when it exists.
PLANES = {
    "h2o2": {"key": "H + H2O2 <=> H2 + HO2", "rows": (0, 1), "file": "h2o2_slope_plane",
             "walks": ["H___H2O2_____H2___HO2_slope"], "ea_lines": (-10, -5, 0, 5, 10), "pad": 0.2,
             "own_labels": {"GRI-Mech 3.0": ("GRI-Mech 3.0", (-0.17, 0.0), "right"),
                            "Burke H2": ("Burke H2,\nGlarborg 2018", (-0.20, -0.05), "right")},
             "walk_label": (-1.9, 0.95), "network": False},
    "h_o2_high": {"key": "H + O2 <=> O + OH", "rows": (36, 37), "file": "h_o2_high_slope_plane",
                  "walks": ["h_o2_high_slope"], "ea_lines": (8, 10, 12, 16), "pad": 0.12,
                  "limits": ((26.75, 27.45), (28.65, 29.45)),
                  "own_labels": {"GRI-Mech 3.0": ("GRI-Mech 3.0", (26.758, 29.168), "left"),
                                 "Burke H2": ("Burke H2,\nGlarborg 2018", (26.76, 29.38), "left")},
                  "labels_at": "place",
                  "walk_label": (-0.045, 0.10), "network": True},
    # the global search (minimal/global_start.py) needs the whole allowed box: its starts fill the box
    "h_o2_high_global": {"key": "H + O2 <=> O + OH", "rows": (36, 37), "file": "h_o2_high_global_plane",
                         "walks": ["h_o2_high_slope"], "ea_lines": (6, 10, 18, 22), "pad": 0.12,
                         "own_labels": {"GRI-Mech 3.0": ("GRI-Mech 3.0", (0.06, -0.08), "left"),
                                        "Burke H2": ("Burke H2,\nGlarborg 2018", (-0.06, 0.12), "right")},
                         "walk_label": (0.12, -0.45), "network": True, "global": "h_o2_high_global"},
}


def reaction_text(key):
    """Return the reaction of a key for the plot, with subscripts and a forward arrow, because the Ea of the plot is
    the Ea of the forward direction: 'H + O2 <=> O + OH' gives 'H + O$_2$ $\\rightarrow$ O + OH'."""
    text = re.sub(r"([A-Za-z])(\d+)", r"\1$_{\2}$", key)
    return text.replace(" <=> ", r" $\rightarrow$ ")


def walk_file(name):
    return OUT / f"{STEM}_directions" / f"{name}.npz"


def group_data():
    """Return the parameter rows, the measurement u of the group, and the allowed limits after step 9.2."""
    measurements = pd.read_csv(RESULTS / "measurements.csv")
    group = np.load(OUT / f"{STEM}_group.npz")
    rows = group["measurement_rows"][group["group"].astype(bool)]
    allowed = pd.read_csv(OUT / f"{STEM}_allowed.csv").set_index("parameter_row").loc[group["parameter_rows"]]
    return (group["parameter_rows"], measurements.uncertainty_2sigma.to_numpy()[rows],
            allowed.allowed_low.to_numpy(), allowed.allowed_high.to_numpy())


def fitting_points(u, walks):
    """Return every simulated point of the walk files and of the slope walks that exist where the whole group fits,
    the number of simulated points read, and the slope walks that exist."""
    found = [walk_file(w) for w in walks if walk_file(w).exists()]
    files = sorted((OUT / f"{STEM}_walks").glob("parameter_*.npz")) + [OUT / f"{STEM}_walks" / "start.npz"] + found
    points, read = [], 0
    for file in files:
        saved = np.load(file)
        read += len(saved["points"])
        fits = np.all(np.abs(saved["misses"]) <= u, axis=1)          # nan (a failed simulation) does not fit
        points.append(saved["points"][fits])
    return np.vstack(points), read, found


def linear_shadow(start, miss, S, u, low, high, i, j):
    """Return the vertices of the shadow of F on parameters i and j in the linear model at start, one per direction
    of the sweep."""
    bounds = list(zip(low - start, high - start))
    A_ub, b_ub = np.vstack([S, -S]), np.concatenate([u - miss, u + miss])
    vertices = []
    for angle in np.linspace(0, 2 * np.pi, DIRECTIONS, endpoint=False):
        objective = np.zeros(len(start))
        objective[i], objective[j] = -np.cos(angle), -np.sin(angle)
        result = linprog(objective, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if not result.success:
            raise RuntimeError(result.message)
        vertices.append(start[[i, j]] + result.x[[i, j]])
    return np.array(vertices)


def network_at(key, t_low, t_high):
    """Return the network values (2) and covariance (2 x 2) of ln k of the rate at the two anchors, or None when the
    network does not cover both anchors."""
    from minimal import priors                      # the rate network needs the job and Cantera
    network, anchors = priors.network_solution()
    index = network.index(key, "ln k")
    if index is None:
        return None
    pick = [int(np.argmin(np.abs(anchors - t))) for t in (t_low, t_high)]
    if not all(network.covered[index[p]] for p in pick):
        return None
    chosen = index[pick]
    return network.value[chosen], network.covariance[np.ix_(chosen, chosen)]


def ellipse(centre, covariance, sigmas):
    """Return the points of the ellipse (x - centre)^T covariance^-1 (x - centre) = sigmas^2 in two dimensions."""
    values, vectors = np.linalg.eigh(covariance)
    angle = np.linspace(0, 2 * np.pi, 361)
    circle = np.vstack([np.cos(angle), np.sin(angle)]) * sigmas * np.sqrt(values)[:, None]
    return (vectors @ circle).T + centre


def draw(name):
    plane = PLANES[name]
    low_row, high_row = plane["rows"]
    use_prosper_style()
    parameter_rows, u, low, high = group_data()
    i, j = list(parameter_rows).index(low_row), list(parameter_rows).index(high_row)
    parameters = pd.read_csv(RESULTS / "parameters" / "parameters.csv")
    t_low, t_high = parameters.anchor_K[low_row], parameters.anchor_K[high_row]
    per_kcal = (1 / t_low - 1 / t_high) / GAS_CONSTANT_KCAL         # ln k(T_high) - ln k(T_low) per kcal/mol of Ea
    fitting, read, walks = fitting_points(u, plane["walks"])
    verified = np.load(OUT / f"{STEM}_verified_points.npz")
    known = verified["point"][verified["counts"].astype(bool)]
    start = np.load(OUT / f"{STEM}_walks" / "start.npz")
    shadow = linear_shadow(start["start"], start["start_miss"], start["start_slopes"], u, low, high, i, j)
    network = network_at(plane["key"], t_low, t_high) if plane["network"] else None

    figure, axis = plt.subplots(figsize=(180 * MM, 178 * MM))
    figure.subplots_adjust(top=0.84)
    # the rate and the mechanism, above the margin labels of the Ea lines
    figure.text(0.02, 0.985, f"{reaction_text(plane['key'])}   ({STEM.replace('_', ' ')})", fontsize=20,
                fontweight="bold", ha="left", va="top")
    pad = plane["pad"]
    x_limits, y_limits = plane.get("limits") or ((low[i] - pad, high[i] + pad), (low[j] - pad, high[j] + pad))
    box_visible = (x_limits[0] < low[i] < x_limits[1] or x_limits[0] < high[i] < x_limits[1]
                   or y_limits[0] < low[j] < y_limits[1] or y_limits[0] < high[j] < y_limits[1])
    label_gap = 0.2 * pad
    xs = np.array(x_limits)

    def ea_label(offset, text):
        """Put a label in the margin where the line of offset leaves the plot: the right side or the top."""
        if x_limits[1] + offset <= y_limits[1]:
            axis.text(x_limits[1] + label_gap, x_limits[1] + offset, text, fontsize=ANNOT_PT, fontweight="bold",
                      va="center", ha="left", clip_on=False)
        else:
            axis.text(y_limits[1] - offset, y_limits[1] + label_gap, text, fontsize=ANNOT_PT, fontweight="bold",
                      va="bottom", ha="center", clip_on=False)

    for ea in plane["ea_lines"]:
        offset = ea * per_kcal
        axis.plot(xs, xs + offset, color="black", lw=2.2, ls=(0, (2, 2)), zorder=1)
        ea_label(offset, f"{ea:+d}" if ea else "0")
    axis.text(x_limits[1] + label_gap, y_limits[1] + label_gap, "Ea\n(kcal/mol)", fontsize=ANNOT_PT,
              fontweight="bold", va="bottom", ha="left", clip_on=False)
    network_text = ""
    if network is not None:
        value, covariance = network
        c = np.array([-1.0, 1.0])
        ea_centre = (c @ value) / per_kcal
        ea_half = SIGMAS * np.sqrt(c @ covariance @ c) / per_kcal
        lower, upper = (ea_centre - ea_half) * per_kcal, (ea_centre + ea_half) * per_kcal
        axis.fill_between(xs, xs + lower, xs + upper, facecolor=COLOURS["green"], alpha=0.30, lw=0, zorder=1)
        ea_label((lower + upper) / 2, f"{ea_centre:.2f}")
        axis.texts[-1].set_color(COLOURS["green"])
        ring = ellipse(value, covariance, SIGMAS)
        axis.plot(ring[:, 0], ring[:, 1], color=COLOURS["green"], lw=OUTLINE_PT, zorder=6)
        sigma = np.sqrt(np.diag(covariance))
        network_text = (f" Green: the rate network of the direct measurements; ellipse = {SIGMAS:g} sigma of ln k at the "
                        f"two anchors ({value[0]:.3f} +- {SIGMAS * sigma[0]:.3f} and {value[1]:.3f} +- "
                        f"{SIGMAS * sigma[1]:.3f}, correlation {covariance[0, 1] / sigma.prod():+.2f}); band = "
                        f"Ea {ea_centre:.2f} +- {ea_half:.2f} kcal/mol ({SIGMAS:g} sigma).")
    axis.plot([low[i], high[i], high[i], low[i], low[i]], [low[j], low[j], high[j], high[j], low[j]],
              color="black", lw=2.2, ls=(0, (8, 4)), zorder=2)
    closed = np.vstack([shadow, shadow[:1]])
    axis.plot(closed[:, 0], closed[:, 1], color=COLOURS["purple"], lw=CURVE_PT, zorder=4)
    axis.scatter(fitting[:, i], fitting[:, j], s=6, color=COLOURS["sky"], lw=0, zorder=3, rasterized=True)
    axis.scatter(known[:, i], known[:, j], s=90, color=COLOURS["blue"], edgecolor="black", lw=1.2, zorder=5)
    walk_text = ""
    for file in walks:
        walk = np.load(file)
        axis.plot([walk["begin"][i], walk["end"][i]], [walk["begin"][j], walk["end"][j]], color=COLOURS["vermilion"],
                  lw=CURVE_PT, zorder=6)
        axis.scatter(walk["end"][i], walk["end"][j], s=200, marker="*", color=COLOURS["vermilion"],
                     edgecolor="black", lw=1.2, zorder=7)
        end_ea = float(walk["factor"]) * float(walk["direction"] @ walk["end"])
        dx, dy = plane["walk_label"]
        axis.annotate(f"Slope walk end\nEa {end_ea:+.1f}", walk["end"][[i, j]],
                      xytext=(walk["end"][i] + dx, walk["end"][j] + dy), fontsize=ANNOT_PT, fontweight="bold",
                      color=COLOURS["vermilion"], arrowprops=dict(arrowstyle="-", color=COLOURS["vermilion"], lw=2.2),
                      bbox=dict(facecolor="white", edgecolor="none", pad=1), zorder=8)
        walk_text += (f" Vermilion: the slope walk from the verified point of the largest Ea to its end, Ea "
                      f"{end_ea:.2f} kcal/mol ({int(walk['rounds'])} rounds; the walk stops because {walk['reason']}).")
    global_text, global_key = "", []
    global_file = walk_file(plane["global"]) if plane.get("global") else None
    if global_file is not None and global_file.exists():
        found = np.load(global_file)
        gi, gj = (list(found["parameter_rows"]).index(r) for r in (low_row, high_row))
        starts, in_group = found["starts"], found["in_group"].astype(bool)
        u_all = pd.read_csv(RESULTS / "measurements.csv").uncertainty_2sigma.to_numpy()[found["measurement_rows"]]
        group_u = u_all[in_group]
        excess = np.where(np.isnan(found["start_miss"][:, in_group]), 10.0,
                          np.maximum(np.abs(found["start_miss"][:, in_group]) - group_u, 0.0) / group_u).sum(axis=1)
        best = np.lexsort((excess, -found["start_group_fit"]))[:len(found["stage2_points"])]
        axis.scatter(starts[:, gi], starts[:, gj], s=40, facecolor="none", edgecolor=COLOURS["grey_points"], lw=1.2,
                     zorder=3)
        for k, sample in enumerate(best):
            end = found["stage2_points"][k]
            axis.plot([starts[sample, gi], end[gi]], [starts[sample, gj], end[gj]], color=COLOURS["orange"],
                      lw=CURVE_PT,
                      zorder=6)
            axis.scatter(end[gi], end[gj], s=150, marker="s", color=COLOURS["orange"], edgecolor="black", lw=1.2,
                         zorder=7)
        stage2_fit = np.sum(np.abs(found["stage2_miss"][:, in_group]) <= group_u, axis=1)
        walk_end = found["walk_end"]
        if np.all(np.isfinite(walk_end)):
            axis.scatter(walk_end[gi], walk_end[gj], s=260, marker="*", color=COLOURS["green"], edgecolor="black",
                         lw=1.2, zorder=8)
        ea = lambda q: (q[..., gj] - q[..., gi]) / per_kcal
        global_key = [("black", "Global starts (open circles)"), (COLOURS["orange"], "Fit search with the target")]
        global_text = (f" Open circles: the {len(starts)} starts of the global search (minimal/global_start.py), moved "
                       f"into the allowed box, the physical rows and the target Ea >= {float(found['target']):.2f} "
                       f"kcal/mol; at the starts, {int(found['start_group_fit'].min())} to "
                       f"{int(found['start_group_fit'].max())} of the {int(in_group.sum())} measurements of the group fit. "
                       f"Orange: the fit search with the target from the {len(best)} best starts; at the ends, "
                       + ", ".join(str(int(v)) for v in stage2_fit) + f" of the {int(in_group.sum())} measurements of "
                       f"the group fit, with Ea " + ", ".join(f"{v:.2f}" for v in ea(found["stage2_points"]))
                       + " kcal/mol."
                       + (f" Green star: the end of the local walk from the first end that fits the group, Ea "
                          f"{ea(walk_end):.2f} kcal/mol." if np.all(np.isfinite(walk_end)) else
                          " No end of the fit search fits the whole group, thus there is no local walk."))
    elif global_file is not None:
        raise SystemExit(f"{global_file} does not exist yet; run minimal/global_start.py first")
    for mechanism, marker in MECHANISMS.items():
        own = parameters[mechanism][[low_row, high_row]].to_numpy()
        axis.scatter(*own, s=180, marker=marker, color="white", edgecolor="black", lw=2.2, zorder=7)
        if mechanism in plane["own_labels"]:
            text, (dx, dy), align = plane["own_labels"][mechanism]
            x, y = (dx, dy) if plane.get("labels_at") == "place" else (own[0] + dx, own[1] + dy)
            axis.text(x, y, text, fontsize=ANNOT_PT, fontweight="bold", ha=align, va="center", zorder=8,
                      bbox=dict(facecolor="white", edgecolor="none", pad=1))
    key = [(COLOURS["blue"], "Simulated points that fit"), (COLOURS["purple"], "Linear model at the start point")]
    if box_visible:
        key.append(("black", "Allowed box (long dashes)"))
    if network is not None:
        key.append((COLOURS["green"], "Direct rate measurements"))
    key += global_key
    for row, (colour, text) in enumerate(key):
        axis.text(0.04, 0.065 * len(key) - 0.065 * row + 0.005, text, transform=axis.transAxes, color=colour,
                  fontsize=ANNOT_PT, fontweight="bold", va="top", zorder=8,
                  bbox=dict(facecolor="white", edgecolor="none", pad=1))
    axis.set_xlim(*x_limits)
    axis.set_ylim(*y_limits)
    units = parameters.units[low_row].replace("ln of ", "").replace("cm3/mol/s", "cm$^3$ mol$^{-1}$ s$^{-1}$")
    axis.set_xlabel(f"ln k at {t_low:.0f} K ({units})")
    axis.set_ylabel(f"ln k at {t_high:.0f} K ({units})")
    outside = [(x, y) for x, y in fitting[:, [i, j]] if not (x_limits[0] <= x <= x_limits[1] and
                                                              y_limits[0] <= y <= y_limits[1])]
    assert not outside, f"{len(outside)} fitting points are outside the axes"
    for problem in check_figure(figure):
        print(problem)
    path = HERE / f"{plane['file']}_{STEM.replace('.', '_')}"
    save(figure, str(path))

    ea_fitting = (fitting[:, j] - fitting[:, i]) / per_kcal
    ea_shadow = (shadow[:, 1] - shadow[:, 0]) / per_kcal
    ea_own = {m: (parameters[m][high_row] - parameters[m][low_row]) / per_kcal for m in MECHANISMS}
    caption = (f"{plane['key']} in GRI-Mech 3.0: ln k at {t_low:.0f} K and at {t_high:.0f} K. Light blue: the "
               f"{len(fitting)} simulated points that fit all {len(u)} measurements of the group (of {read} simulated "
               f"points in the walk files{' and the slope walk' if walks else ''}); their Ea goes from "
               f"{ea_fitting.min():.1f} to {ea_fitting.max():.1f} kcal/mol. Dark blue: the {len(known)} verified "
               f"points of step 9. Purple: the shadow of F in the linear model at the start point (Ea "
               f"{ea_shadow.min():.1f} to {ea_shadow.max():.1f} kcal/mol); this is a model, not a bound. Open "
               f"markers: the own points of the three mechanisms (Ea "
               + ", ".join(f"{m} {e:.1f}" for m, e in ea_own.items()) + " kcal/mol)."
               + walk_text + network_text + global_text
               + " Dashed lines: constant Ea. "
               + ("Dashed box: the allowed box after step 9.2." if box_visible else
                  f"The allowed box after step 9.2 ({low[i]:.2f} to {high[i]:.2f} and {low[j]:.2f} to {high[j]:.2f}) "
                  f"is wider than the axes."))
    Path(f"{path}_caption.txt").write_text(caption + "\n")
    print(caption)


if __name__ == "__main__":
    for chosen in sys.argv[1:] or list(PLANES):
        draw(chosen)
