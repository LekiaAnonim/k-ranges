"""Figure: k(T) of OH + H2O2 -> H2O + HO2 in GRI-Mech 3.0, Burke H2 and Glarborg 2018, against the Lennard-Jones
collision rate constant of OH and H2O2.

The curves come from the core files of the physical run (rates.py). The figure also shows the temperatures of the
shock-tube measurements of Hippler et al. (1995), the source of the GRI-Mech 3.0 expression, and the initial
temperatures of the ignition-delay measurements in the GRI-Mech 3.0 group of the physical run.

Run (from k_ranges, in the ratecamp environment):
    python -m reports.gri_oh_h2o2_collision_limit.fig_rate_and_collision_limit
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path.home() / ".claude/skills/prosper-plots/assets"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullFormatter
from prosper_style import use_prosper_style, save, check_figure, COLOURS, MM, OUTLINE_PT, ANNOT_PT

from reports.gri_oh_h2o2_collision_limit import rates

HERE = Path(__file__).resolve().parent
RESULTS = rates.K_RANGES / "results_physical"
HIPPLER_RANGE_K = (930.0, 1680.0)     # the temperatures of the measurements of Hippler et al. (1995), from the title


def group_temperatures():
    """Return the initial temperatures of the measurements in the GRI-Mech 3.0 group of the physical run."""
    measurements = pd.read_csv(RESULTS / "measurements.csv")
    group = np.load(RESULTS / "minimal" / "GRI-Mech_3.0_group.npz")["group"].astype(bool)
    return measurements.temperature_K.to_numpy()[group]


def main():
    use_prosper_style()
    t = np.linspace(800.0, 3000.0, 600)
    gri = rates.rate("GRI-Mech 3.0", t)
    burke = rates.rate("Burke H2", t)
    glarborg = rates.rate("Glarborg 2018", t)
    z = rates.collision_rate(t)
    crossing = rates.crossing_temperature("GRI-Mech 3.0")
    measured = group_temperatures()

    fig, ax = plt.subplots(figsize=(180 * MM, 125 * MM))
    low, high = 1e11, 3e16
    ax.axvspan(*HIPPLER_RANGE_K, color="#E3E3E3", zorder=0, lw=0)
    ax.text(np.mean(HIPPLER_RANGE_K), 1.15e16, "Hippler et al. 1995\nmeasured range", ha="center", va="top",
            fontsize=ANNOT_PT, fontweight="bold", color=COLOURS["black"])
    # the initial temperatures of the group: a rug at the bottom of the plot
    ax.vlines(measured, low, low * 1.6, color=COLOURS["grey_points"], lw=1.2, zorder=2)
    ax.text(2050, low * 1.15, f"ignition-delay group\n(n = {len(measured)})", ha="left", va="bottom",
            fontsize=ANNOT_PT, fontweight="bold", color=COLOURS["black"])

    ax.plot(t, z, color=COLOURS["vermilion"], lw=OUTLINE_PT, ls=(0, (5, 2)), zorder=4)
    ax.plot(t, burke, color=COLOURS["blue"], lw=OUTLINE_PT, zorder=5)
    ax.plot(t, glarborg, color=COLOURS["sky"], lw=OUTLINE_PT * 0.6, ls=(0, (2, 2)), zorder=6)
    ax.plot(t, gri, color=COLOURS["black"], lw=OUTLINE_PT, zorder=7)
    ax.plot([crossing], [rates.collision_rate([crossing])[0]], "o", ms=13, mfc="white", mec=COLOURS["black"],
            mew=3, zorder=8)

    ax.text(2330, 1.15e16, "GRI-Mech 3.0", ha="right", va="top",
            fontsize=ANNOT_PT, fontweight="bold", color=COLOURS["black"])
    ax.text(2950, rates.collision_rate([2950])[0] * 1.6, "collision rate $Z_\\mathrm{LJ}$", ha="right",
            va="bottom", fontsize=ANNOT_PT, fontweight="bold", color=COLOURS["vermilion"])
    ax.text(2950, rates.rate("Burke H2", [2950])[0] * 0.45, "Burke H2 and Glarborg 2018", ha="right", va="top",
            fontsize=ANNOT_PT, fontweight="bold", color=COLOURS["blue"])
    ax.annotate(f"$k = Z_\\mathrm{{LJ}}$ at {crossing:.0f} K", xy=(crossing, rates.collision_rate([crossing])[0]),
                xytext=(1010, 8e14), fontsize=ANNOT_PT, fontweight="bold", color=COLOURS["black"],
                arrowprops=dict(arrowstyle="-|>", lw=2.2, color=COLOURS["black"], mutation_scale=20))

    ax.set_yscale("log")
    ax.set_xlim(800, 3000)
    ax.set_ylim(low, high)
    ax.yaxis.set_major_locator(FixedLocator([1e11, 1e12, 1e13, 1e14, 1e15, 1e16]))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Temperature (K)")
    ax.set_ylabel("$k$ (cm$^3$ mol$^{-1}$ s$^{-1}$)")
    for series in (gri, burke, glarborg, z):
        assert np.all((series > low) & (series < high)), "a curve leaves the axis limits"

    for problem in check_figure(fig):
        print(problem)
    save(fig, str(HERE / "figures" / "rate_and_collision_limit"))
    return crossing


if __name__ == "__main__":
    (HERE / "figures").mkdir(exist_ok=True)
    main()
