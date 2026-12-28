"""Figure: k0 of H2O2 -> OH + OH with H2O as collider at each verified point of the physical run with the laws on the
cluster, divided by the strong-collision limit k0_max, for GRI-Mech 3.0, Burke H2 and Glarborg 2018.

The limit is Troe's strong-collision rate constant with the upper limit of each uncertain factor
(reports/strong_collision/strong_collision.py; minimal/strong_collision.py):

    k0_max(T) = Z_LJ(T) x vibrational_part(T) x upper_factor(T),

with Z_LJ the Lennard-Jones collision rate constant of H2O2 and H2O of the run (law A2), vibrational_part =
exp(-E0/kT) / Q_vib x the integral of the harmonic density of states above E0, and upper_factor the upper limit of
F_anh F_rot F_rot,int. Thus

    ln(k0 / k0_max) = ln(k0 / Z_LJ) - ln(vibrational_part x upper_factor) = ln(k0 / Z_LJ) - ln_ceiling_over_Z,

and a value above 0 needs a collision efficiency beta_c above 1.

Each thin line is one verified point. The thick dashed line is the published k0. The dashed red line is k0_max with
the largest published Lennard-Jones parameters of H2O2 (z_largest_over_run of the test). The right column shows the
lowest temperatures, where the points of all three mechanisms cross the limit, on a finer scale of the y axis; it
starts at the lowest temperature of the laws and ends at the end of the lowest interval in which a point of some
mechanism is above the limit, rounded up to ZOOM_STEP_K. A mechanism with a point above the limit at every temperature
does not set this end. The zoom cuts the lines that leave its range.

Run (from k_ranges, in the ratecamp environment, with no other job imported):
    python -m reports.gri_oh_h2o2_collision_limit.fig_strong_collision_points
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from prosper_style import use_prosper_style, save, check_figure, COLOURS, MM, OUTLINE_PT, ANNOT_PT

from reports.strong_collision import strong_collision as sc

HERE = Path(__file__).resolve().parent
MECHANISMS = [("GRI-Mech 3.0", COLOURS["black"]), ("Burke H2", COLOURS["blue"]), ("Glarborg 2018", COLOURS["sky"])]
LABEL_COLOUR = {COLOURS["sky"]: "#2F7FB0"}     # sky is too light for text; a darker shade of it for the label
FULL_Y = (-1.8, 2.6)
LABEL_BAND = 1.35               # the band above this value holds the labels; no line reaches it
ZOOM_Y = (-0.5, 0.7)
ZOOM_STEP_K = 50.0


def excess_over_limit(folder):
    """Return {mechanism: (temperatures, ln(k0/k0_max) at each verified point (points x temperatures), the same at the
    published point, ln of the largest published Z_LJ over the Z_LJ of the run)} for H2O2 -> OH + OH with H2O."""
    limit = pd.read_csv(sc.OUT)
    limit = limit[(limit.reaction == "H2O2 -> OH + OH") & (limit.collider == "H2O")]
    rows = sc.mechanism_rows("H2O2 <=> OH + OH", "forward", folder)
    rows = rows[rows.collider == "H2O"]
    found = {}
    for name, _ in MECHANISMS:
        mine = limit[limit.mechanism == name].set_index("temperature_K")
        own = rows[(rows.mechanism == name) & rows.temperature_K.isin(mine.index)].sort_values("temperature_K")
        t = own.temperature_K.to_numpy()
        ceiling = mine.ln_ceiling_over_Z.loc[t].to_numpy()
        points = np.vstack(own.verified_values.to_numpy()).T - ceiling
        found[name] = (t, points, own.ln_k0_over_Z.to_numpy() - ceiling,
                       np.log(mine.z_largest_over_run.loc[t].to_numpy()))
    return found


def lowest_interval_end(t, points):
    """Return the last temperature of the interval that starts at the lowest temperature in which some point is above
    the limit, or the lowest temperature when no point is above there."""
    above = (points > 0).any(axis=0)
    end = t[0]
    for temperature, is_above in zip(t, above):
        if not is_above:
            break
        end = temperature
    return end


def above_at_every_temperature(points):
    """Return True when some point is above the limit at every temperature."""
    return bool((points > 0).any(axis=0).all())


def later_interval_start(t, points):
    """Return the first temperature above the lowest interval (lowest_interval_end) at which some point is above the
    limit again, or None."""
    above = (points > 0).any(axis=0)
    after = t > lowest_interval_end(t, points)
    again = t[after & above & ~((t == t[0]) & above[0])]
    return float(again[0]) if len(again) else None


def main():
    use_prosper_style()
    cluster = excess_over_limit(sc.VERIFIED)
    t_low = min(t[0] for t, _, _, _ in cluster.values())
    ends = [lowest_interval_end(t, p) for t, p, _, _ in cluster.values() if not above_at_every_temperature(p)]
    zoom_top = ZOOM_STEP_K * np.ceil(max(ends) / ZOOM_STEP_K)
    fig, axes = plt.subplots(3, 2, figsize=(180 * MM, 215 * MM), sharex="col",
                             gridspec_kw={"width_ratios": [2.8, 1.0], "hspace": 0.10, "wspace": 0.24})
    counts = {}
    for row, (name, colour) in enumerate(MECHANISMS):
        t, points, published, largest_z = cluster[name]
        above = int((points > 0).any(axis=1).sum())
        counts[name] = (above, len(points))
        for col, ax in enumerate(axes[row]):
            for p in points:
                ax.plot(t, p, color=colour, lw=1.4, alpha=0.8, zorder=3)
            ax.axhline(0.0, color=COLOURS["black"], lw=OUTLINE_PT, zorder=5)
            ax.plot(t, largest_z, color=COLOURS["vermilion"], lw=3, ls=(0, (5, 2)), zorder=4)
            if col == 0:
                ax.plot(t, published, color=colour, lw=OUTLINE_PT, ls=(0, (2, 1.5)), zorder=6)
                ax.set_xlim(t_low, t.max())
                ax.set_ylim(*FULL_Y)
                ax.set_yticks([-1, 0, 1, 2])
                for series in (*points, published, largest_z):
                    assert np.all((series > FULL_Y[0]) & (series < LABEL_BAND)), f"{name}: a line leaves the axis " \
                                                                                   "or reaches the labels"
            else:
                ax.set_xlim(t_low, zoom_top)
                ax.set_ylim(*ZOOM_Y)
                ax.set_yticks([-0.4, 0.0, 0.4])
                ax.set_xticks([1000, 1100])
        ax = axes[row, 0]
        ax.text(0.045, 0.95, name, transform=ax.transAxes, ha="left", va="top", fontsize=ANNOT_PT + 2,
                fontweight="bold", color=LABEL_COLOUR.get(colour, colour))
        ax.text(0.045, 0.80, f"{above} of {len(points)} verified points above",
                transform=ax.transAxes, ha="left", va="top", fontsize=ANNOT_PT, fontweight="bold",
                color=COLOURS["black"])
        ax.set_ylabel("ln($k_0$ / $k_0^{\\max}$)")
    # the labels of the two limits, in the empty band of the Burke H2 panel
    middle = axes[1, 0]
    middle.text(2000, -0.10, "$k_0^{\\max}$ ($\\beta_c$ = 1)", ha="center", va="top",
                fontsize=ANNOT_PT, fontweight="bold", color=COLOURS["black"], zorder=10)
    middle.text(3000, 0.45, "$k_0^{\\max}$, largest published $Z_\\mathrm{LJ}$", ha="right", va="bottom",
                fontsize=ANNOT_PT, fontweight="bold", color=COLOURS["vermilion"], zorder=10)
    axes[0, 1].text(0.5, 1.04, f"{t_low:.0f}–{zoom_top:.0f} K", transform=axes[0, 1].transAxes, ha="center",
                    va="bottom", fontsize=ANNOT_PT, fontweight="bold", color=COLOURS["black"])
    axes[-1, 0].set_xlabel("Temperature (K)")
    axes[-1, 1].set_xlabel("$T$ (K)")

    for problem in check_figure(fig):
        if "thinner than the 2.2 pt frame" not in problem:      # the lines of single points are thin on purpose
            print(problem)
    save(fig, str(HERE / "figures" / "strong_collision_points"))
    return {"counts": counts, "zoom_top_K": float(zoom_top),
            "above_again_K": {name: later_interval_start(t, p) for name, (t, p, _, _) in cluster.items()},
            "above_everywhere": {name: above_at_every_temperature(p) for name, (t, p, _, _) in cluster.items()},
            "least_excess": {name: float(p.min()) for name, (t, p, _, _) in cluster.items()}}


if __name__ == "__main__":
    (HERE / "figures").mkdir(exist_ok=True)
    print(main())
