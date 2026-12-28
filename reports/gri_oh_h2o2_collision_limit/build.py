"""Build the PDF of the report on the rate constant of OH + H2O2 -> H2O + HO2 in GRI-Mech 3.0
(gri_oh_h2o2_collision_limit.tex).

The script reads the core files, the parameters, the screening and the prior rows of the physical run
(results_physical/), the result of capped_check.py (capped_check.npz) and the result of law_scan.py (law_scan.csv,
law_scan.json: the search of the three mechanisms over the whole temperature range of the laws) and the result of
z_uncertainty.py (z_uncertainty.csv: k/Z over the published Lennard-Jones parameters and three collision models). It writes numbers.tex (one LaTeX macro for
each number), table_rate.tex, the figure, and runs latexmk. No number of the PDF is typed by hand, except the
citations and the temperature range of the measurements of Hippler et al. (1995), from the title of that paper.

Run (from k_ranges, in the ratecamp environment), after capped_check.py, law_scan.py and z_uncertainty.py:
    K_RANGES_JOB=minimal/jobs/physical_check_local.yaml python -m reports.gri_oh_h2o2_collision_limit.build
"""
import json
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from reports.gri_oh_h2o2_collision_limit import rates
from reports.gri_oh_h2o2_collision_limit import fig_rate_and_collision_limit as figure

HERE = Path(__file__).resolve().parent
RESULTS = rates.K_RANGES / "results_physical"
AVOGADRO = 6.02214076e23
BOLTZMANN_CGS = 1.380649e-16
TABLE_TEMPERATURES = [1000, 1250, 1500, 1680, 2000, 2554, 3000]
HO2_OH_TABLE_TEMPERATURES = [1000, 1500, 2000, 2554, 3000]     # and the crossing and T_hi of law_scan.json
ACTIVE_LIMIT_KEY = ("sensitivities", "active_limit")


def macro(name, value):
    return f"\\newcommand{{\\{name}}}{{{value}}}\n"


def power(value, digits=2):
    """Return a number as LaTeX a \\times 10^{n}."""
    mantissa, exponent = f"{value:.{digits - 1}e}".split("e")
    return f"\\ensuremath{{{mantissa}\\times10^{{{int(exponent)}}}}}"


def hard_sphere_rate(temperatures):
    """Return pi sigma_AB^2 times the mean relative speed (cm3/mol/s): the collision rate without Omega(2,2)*."""
    sigma, _, mu = rates.lennard_jones()
    t = np.asarray(temperatures, dtype=float)
    return AVOGADRO * np.pi * (sigma * 1e-8) ** 2 * np.sqrt(8 * BOLTZMANN_CGS * t / (np.pi * mu / AVOGADRO))


def prior_rows():
    """Return the fixed prior rows of GRI-Mech 3.0 in the physical run that fail: (name, excess in ln k)."""
    from minimal import problem, priors
    group = np.load(RESULTS / "minimal" / "GRI-Mech_3.0_group.npz")
    rows = priors.priors_of(problem.problem_of("GRI-Mech 3.0", parameter_rows=group["parameter_rows"])).fixed_rows
    return [(name, value) for name, _, value in rows if value > 1e-9]


def state_at_delay(point_index, measurement_row, crossing):
    """Simulate one measurement at one verified point of GRI-Mech 3.0 with the published rate constant. Return the
    simulated delay (s), the temperature at that time (K), and the first time (s) at which the temperature is above
    crossing. The reactor is the constant-volume reactor of minimal/simulate.py; the measurement has no pressure
    rise, so the simulation needs no moving wall."""
    import cantera as ct
    from minimal import core, fit_test
    from minimal import parameter_space as space
    from minimal import simulate
    parameters = pd.read_csv(space.OUT / "parameters.csv")
    group = np.load(RESULTS / "minimal" / "GRI-Mech_3.0_group.npz")
    verified = np.load(RESULTS / "minimal" / "GRI-Mech_3.0_verified_points.npz")
    measurement = pd.read_csv(core.MEASUREMENTS).loc[measurement_row]
    if not np.isnan(measurement.pressure_rise_per_s):
        raise ValueError("this check is for a measurement without a pressure rise")
    mechanism = simulate.Mechanism("GRI-Mech 3.0", parameters)
    mechanism.set_point(fit_test.point_of(parameters, "GRI-Mech 3.0", group["parameter_rows"],
                                          verified["point"][point_index]))
    delay, _ = mechanism.ignition_delay(measurement)
    gas = mechanism.gas
    gas.TPX = (measurement.temperature_K, measurement.pressure_Pa,
               {space.species_name(gas, s): x for s, x in json.loads(measurement.mixture).items()})
    reactor = ct.IdealGasReactor(gas, clone=False)
    network = ct.ReactorNet([reactor])
    network.max_time_step = measurement.delay_s / simulate.STEPS_PER_DELAY
    times, temperatures = [0.0], [measurement.temperature_K]
    while network.time < 1.2 * delay:
        network.step()
        times.append(network.time)
        temperatures.append(reactor.T)
    times, temperatures = np.array(times), np.array(temperatures)
    return delay, float(np.interp(delay, times, temperatures)), float(times[np.argmax(temperatures > crossing)])


def arrhenius_text(terms):
    """Return the sum of the Arrhenius terms of an expression as LaTeX, in cm3/mol/s and cal/mol."""
    parts = []
    for a, b, ea in terms:
        part = power(a * rates.SI_TO_CGS, 3)
        if b != 0:
            part += f"\,T^{{{b:g}}}"
        part += rf"\exp\!\left({-ea / 4184.0:+,.0f}~\mathrm{{cal/mol}}/RT\right)".replace(",", "{,}")
        parts.append(part)
    return " + ".join(parts)


def scan_numbers():
    """Return the macros of the search over the whole temperature range (law_scan.csv, law_scan.json) and of
    HO2 + OH -> H2O + O2, and write table_ho2_oh.tex."""
    from scipy.optimize import brentq
    scan = pd.read_csv(HERE / "law_scan.csv")
    summary = json.loads((HERE / "law_scan.json").read_text())
    t_lo, t_hi = summary["t_lo"], summary["t_hi"]
    out = macro("LawTlo", f"{t_lo:.0f}") + macro("LawThi", f"{t_hi:.0f}")
    for prefix, name in (("Burke", "Burke H2"), ("Glarborg", "Glarborg 2018"), ("Gri", "GRI-Mech 3.0")):
        found = summary["mechanisms"][name]
        out += macro(f"ScanLaws{prefix}", str(found["laws"]))
        out += macro(f"ScanRows{prefix}", f"{found['rows']:,}".replace(",", "{,}"))
        out += macro(f"ScanLawsBroken{prefix}", str(int((scan.mechanism == name).sum()) if len(scan) else 0))
    gri = scan[scan.mechanism == "GRI-Mech 3.0"]
    h2o2 = gri[gri.law.str.contains(rates.EQUATION, regex=False)].iloc[0]
    ho2 = gri[gri.law.str.contains(rates.HO2_OH, regex=False)].iloc[0]
    out += macro("ScanHtwoOtwoLowK", f"{h2o2.lowest_K:.0f}")
    out += macro("ScanHoLowK", f"{ho2.lowest_K:.0f}")
    out += macro("ScanHoExcess", f"{ho2.largest_excess:.4f}")
    out += macro("ScanHoPercent", f"{(np.exp(ho2.largest_excess) - 1) * 100:.1f}")
    # HO2 + OH in the three mechanisms
    z = lambda t: rates.pair_collision_rate("HO2", "OH", t)
    k = {name: (lambda t, name=name: rates.term_values(rates.entries_of(name, rates.HO2_OH), t).sum(axis=0))
         for name in rates.MECHANISMS}
    gap = lambda t: np.log(k["GRI-Mech 3.0"]([t])[0]) - np.log(z([t])[0])
    crossing = brentq(gap, 2000.0, t_hi)
    out += macro("HoCrossK", f"{crossing:.0f}")
    for prefix, name in (("Gri", "GRI-Mech 3.0"), ("Burke", "Burke H2"), ("Glarborg", "Glarborg 2018")):
        out += macro(f"Ho{prefix}Expression", arrhenius_text(rates.entries_of(name, rates.HO2_OH)))
        out += macro(f"Ho{prefix}OverZThi", f"{(k[name]([t_hi]) / z([t_hi]))[0]:.2f}")
    grid = np.linspace(t_lo, t_hi, 400)
    factor = max(k[name](grid).max() / k[name](grid).min() for name in ("Burke H2", "Glarborg 2018"))
    out += macro("HoOtherFactor", f"{factor:.1f}")
    out += macro("HoGriFactor", f"{k['GRI-Mech 3.0'](grid).max() / k['GRI-Mech 3.0'](grid).min():.0f}")
    out += macro("HoGriOverBurkeThi", f"{(k['GRI-Mech 3.0']([t_hi]) / k['Burke H2']([t_hi]))[0]:.0f}")
    lines = []
    for t in HO2_OH_TABLE_TEMPERATURES + [crossing, t_hi]:
        zt = z([t])[0]
        lines.append(f"{t:.0f} & ${power(k['GRI-Mech 3.0']([t])[0])}$ & ${power(k['Burke H2']([t])[0])}$ & "
                     f"${power(k['Glarborg 2018']([t])[0])}$ & ${power(zt)}$ & "
                     f"{k['GRI-Mech 3.0']([t])[0] / zt:.3f} \\\\")
    (HERE / "table_ho2_oh.tex").write_text("\n".join(lines) + "\n\\bottomrule\n")
    # the moves of the base point of GRI-Mech 3.0 (step 4 of the physical run with the laws)
    moves = pd.DataFrame(summary["base_moves"])
    for label, equation in (("HtwoOtwo", rates.EQUATION), ("Ho", rates.HO2_OH)):
        mine = moves[(moves.mechanism == "GRI-Mech 3.0") & (moves.key == equation)].sort_values("anchor_K")
        out += macro(f"Base{label}Moves", "; ".join(f"${c:+.4f}$ at {t:.0f}~K" for c, t in zip(mine.change, mine.anchor_K)))
    other = int((moves.mechanism != "GRI-Mech 3.0").sum())
    out += macro("BaseOtherText", "The base points of Burke H2 and Glarborg 2018 are their published points."
                 if other == 0 else f"In the other two mechanisms, {other} parameters move.")
    return out


def z_numbers():
    """Return the macros of the uncertainty of Z (z_uncertainty.csv) and write table_z_sets.tex (the parameter
    sets) and table_z.tex (k/Z of each set and collision model)."""
    import string
    table = pd.read_csv(HERE / "z_uncertainty.csv")
    models = list(dict.fromkeys(table.model))
    columns = ["OH_epsilon_K", "OH_sigma_A", "HO2_epsilon_K", "HO2_sigma_A", "H2O2_epsilon_K", "H2O2_sigma_A"]
    sets = table.drop_duplicates(columns)
    labels = dict(zip(map(tuple, sets[columns].to_numpy()), string.ascii_uppercase))
    set_lines, ratio_lines = [], []
    for key, label in labels.items():
        mine = table[(table[columns].to_numpy() == np.array(key)).all(axis=1)].set_index("model")
        files = int(mine.files.iloc[0])
        set_lines.append(f"{label} & {key[0]:g} & {key[1]:g} & {key[2]:g} & {key[3]:g} & {key[4]:g} & {key[5]:g} & "
                         f"{files} \\\\")
        ratio_lines.append(f"{label} & " + " & ".join(f"{mine.loc[m, 'ho2_oh_k_over_z']:.2f}" for m in models)
                           + " & " + " & ".join(f"{mine.loc[m, 'oh_h2o2_k_over_z']:.1f}" for m in models) + " \\\\")
    (HERE / "table_z_sets.tex").write_text("\n".join(set_lines) + "\n\\bottomrule\n")
    (HERE / "table_z.tex").write_text("\n".join(ratio_lines) + "\n\\bottomrule\n")
    law = table[table.model == "Lennard-Jones, Omega(2,2)*"]
    gri_set = law[(law.OH_epsilon_K == 80.0) & (law.OH_sigma_A == 2.75) & (law.HO2_epsilon_K == 107.4)
                  & (law.HO2_sigma_A == 3.458)].iloc[0]
    out = macro("ZSets", str(len(labels))) + macro("ZFiles", str(int(sets.files.sum())))
    out += macro("ZCombinations", str(len(table)))
    out += macro("ZHoMin", f"{table.ho2_oh_k_over_z.min():.2f}") + macro("ZHoMax", f"{table.ho2_oh_k_over_z.max():.2f}")
    out += macro("ZHoAbove", str(int((table.ho2_oh_k_over_z > 1).sum())))
    out += macro("ZHoLaw", f"{gri_set.ho2_oh_k_over_z:.2f}")
    out += macro("ZHtwoMin", f"{table.oh_h2o2_k_over_z.min():.1f}")
    out += macro("ZHtwoMax", f"{table.oh_h2o2_k_over_z.max():.1f}")
    out += macro("ZSpreadRatio", f"{table.ho2_oh_k_over_z.max() / table.ho2_oh_k_over_z.min():.1f}")
    return out


def strong_collision_numbers():
    """Return the macros of the strong-collision test (reports/strong_collision: strong_collision.csv, the molecular
    constants and the check against Troe 1977, Table I) and write table_strong_limit.tex (the limit of each
    dissociation), table_strong_beta.tex (the smallest beta_c of each mechanism) and table_strong_box.tex (the box and
    the verified points above the limit)."""
    import yaml
    from reports.strong_collision import strong_collision as sc
    table = pd.read_csv(sc.OUT)
    constants = yaml.safe_load(sc.CONSTANTS.read_text())
    mechanisms = ["GRI-Mech 3.0", "Burke H2", "Glarborg 2018"]
    t_top = table.temperature_K.max()
    out = macro("SCTop", f"{t_top:.0f}")
    latex = lambda species: re.sub(r"(\d+)", r"$_{\1}$", species)
    label_of = lambda reaction: latex(reaction.split(" -> ")[0]) + r" $\rightarrow$ " + latex(reaction.split(" -> ")[1])

    # the treatment of the torsion of H2O2 that gives the limit: the text expects the rotor at every temperature
    torsion = table[table.reaction.str.startswith("H2O2 -> ")].treatment.unique()
    if list(torsion) != ["rotors"]:
        raise SystemExit(f"the text expects the treatment with the rotor for H2O2 at every temperature; found {torsion}")

    # the rotor equations against Troe 1977, Table I (C2H6, HNO3 and H2O2)
    from reports.strong_collision import check_strong_collision as rotor_check
    rotors = pd.DataFrame(rotor_check.check_troe_table())
    ratios = ["F_rot_int_ratio", "F_free_ratio", "F_tors_ratio"]
    for prefix, molecules in (("Others", ["C2H6", "HNO3"]), ("HtwoOtwo", ["H2O2"])):
        mine = rotors[rotors.molecule.isin(molecules)][ratios].to_numpy()
        out += macro(f"SCRotor{prefix}", f"{mine.min():.2f}--{mine.max():.2f}")
    if (rotors.limit_minus_troe_k0_sc <= 0).any():
        raise SystemExit("the text expects the limit above Troe's strong-collision k0 for every molecule of his table")
    out += macro("SCRotorMargin", f"{rotors.limit_minus_troe_k0_sc.min():.2f}--{rotors.limit_minus_troe_k0_sc.max():.2f}")
    out += macro("SCRotorRows", str(len(rotors)))

    # the check against Troe 1977, Table I
    checks = sc.troe_checks()
    for prefix, molecule in (("HtwoOtwo", "H2O2"), ("HtwoO", "H2O"), ("HOtwo", "HO2")):
        mine = checks[checks.molecule == molecule].ratio
        out += macro(f"SCTroe{prefix}", f"{mine.min():.2f}--{mine.max():.2f}")

    # the limit of each dissociation, below Z_LJ
    shown = [1000.0, 2000.0, t_top]
    lines = []
    for dissociation in constants["dissociations"]:
        name, products = dissociation["molecule"], dissociation["products"]
        formation = constants["enthalpy_of_formation_0K_kJ_per_mol"]
        e0 = sum(n * formation[p] for p, n in products.items()) - formation[name]
        s = len(sc.frequencies_of(name, constants["molecules"]))
        m = sc.disappearing_oscillators(name, products, constants["molecules"])
        mine = table[table.reaction.str.startswith(f"{name} -> ")].drop_duplicates("temperature_K")
        below = [-mine.loc[mine.temperature_K == t, "ln_ceiling_over_Z"].iloc[0] for t in shown]
        lines.append(f"{label_of(mine.reaction.iloc[0])} & {e0:.1f} & {s} & {m} & "
                     + " & ".join(f"{b:.1f}" for b in below) + " \\\\")
    (HERE / "table_strong_limit.tex").write_text("\n".join(lines) + "\n\\bottomrule\n")
    out += macro("SCShownT", ", ".join(f"{t:.0f}" for t in shown))

    # the smallest beta_c of each mechanism, the largest over the temperatures
    lines = []
    for reaction in table.reaction.unique():
        for colliders, text in ((["H2O"], "H$_2$O"), (["Ar", "H2", "N2", "O2"], "Ar, H$_2$, N$_2$, O$_2$")):
            mine = table[(table.reaction == reaction) & table.collider.isin(colliders)]
            values = [mine[mine.mechanism == n].smallest_beta_c.max() for n in mechanisms]
            lines.append(f"{label_of(reaction)} & {text} & " + " & ".join(
                (f"\\textbf{{{v:.2f}}}" if v > 1 else f"{v:.2g}" if v < 0.1 else f"{v:.2f}") for v in values) + " \\\\")
    (HERE / "table_strong_beta.tex").write_text("\n".join(lines) + "\n\\bottomrule\n")

    # the term of GRI-Mech 3.0 above the limit, with the Z_LJ of the run and with the largest published Z_LJ
    above = table[table.smallest_beta_c > 1]
    groups = above.groupby(["reaction", "mechanism", "collider"]).size()
    if len(groups) != 1 or groups.index[0] != ("H2O2 -> OH + OH", "GRI-Mech 3.0", "H2O"):
        raise SystemExit(f"the text expects one term above the strong-collision limit; the test finds {list(groups.index)}")
    out += macro("SCGriLowK", f"{above.temperature_K.min():.0f}")
    out += macro("SCGriBeta", f"{above.smallest_beta_c.max():.2f}")
    gri = table[(table.reaction == "H2O2 -> OH + OH") & (table.mechanism == "GRI-Mech 3.0") & (table.collider == "H2O")]
    out += macro("SCGriBetaLow", f"{gri.loc[gri.temperature_K == 1000.0, 'smallest_beta_c'].iloc[0]:.2f}")
    above_z = table[table.smallest_beta_c_largest_Z > 1]
    if set(map(tuple, above_z[["reaction", "mechanism", "collider"]].drop_duplicates().to_numpy())) != set(groups.index):
        raise SystemExit("the text expects the same term above the limit with the largest Z_LJ")
    out += macro("SCGriLowKZ", f"{above_z.temperature_K.min():.0f}")
    out += macro("SCGriBetaZ", f"{above_z.smallest_beta_c_largest_Z.max():.2f}")
    if gri.smallest_beta_c.idxmax() != gri.temperature_K.idxmax() or \
            gri.smallest_beta_c_largest_Z.idxmax() != gri.temperature_K.idxmax():
        raise SystemExit("the text expects the largest beta_c of the term at the highest temperature")
    out += macro("SCZRatioMin", f"{gri.z_largest_over_run.min():.2f}")
    out += macro("SCZRatio", f"{gri.z_largest_over_run.max():.2f}")
    out += macro("SCZSets", str(len(pd.read_csv(sc.TRANSPORT_SETS)[["H2O2_epsilon_K", "H2O2_sigma_A"]]
                                    .drop_duplicates())))
    gri_ar = table[(table.reaction == "H2O2 -> OH + OH") & (table.mechanism == "GRI-Mech 3.0") & (table.collider == "Ar")]
    out += macro("SCGriArBeta", f"{gri_ar.smallest_beta_c.max():.2f}")
    others = table[~((table.reaction == "H2O2 -> OH + OH") & (table.mechanism == "GRI-Mech 3.0")
                     & (table.collider == "H2O"))]
    largest = others.loc[others.smallest_beta_c.idxmax()]
    out += macro("SCOtherBeta", f"{largest.smallest_beta_c:.2f}")
    out += macro("SCOtherTerm", f"{label_of(largest.reaction)}, {largest.mechanism}, M = {latex(largest.collider)}, "
                                f"{largest.temperature_K:.0f}~K")

    # the k0 of H2O2 dissociation in GRI-Mech 3.0 and Burke H2 (the parameters of the run with the laws)
    parameters = pd.read_csv(rates.K_RANGES / "results_physical_laws" / "parameters" / "parameters.csv")
    k0 = parameters[(parameters.key == "H2O2 <=> OH + OH") & (parameters.kind == "ln k0(Ar)")].sort_values("anchor_K")
    ratio = np.exp(k0["GRI-Mech 3.0"] - k0["Burke H2"]).to_numpy()
    out += macro("SCArRatioLow", f"{ratio[0]:.1f}") + macro("SCArRatioTop", f"{ratio[-1]:.1f}")
    out += macro("SCArLowK", f"{k0.anchor_K.iloc[0]:.0f}") + macro("SCArTopK", f"{k0.anchor_K.iloc[-1]:.0f}")
    water = parameters[(parameters.key == "H2O2 <=> OH + OH") & (parameters.kind == "ln k0(H2O)/k0(Ar)")].iloc[0]
    out += macro("SCWaterGri", f"{np.exp(water['GRI-Mech 3.0']):.1f}") + macro("SCWaterBurke", f"{np.exp(water['Burke H2']):.1f}")

    # the allowed box and the verified points above the limit
    cut = table[table.box_above_ceiling > 0]
    lines = []
    for (reaction, collider), _ in cut.groupby(["reaction", "collider"], sort=False):
        mine = table[(table.reaction == reaction) & (table.collider == collider)]
        cells = []
        for n in mechanisms:
            box = mine[mine.mechanism == n].box_above_ceiling.max()
            verified = mine[mine.mechanism == n].verified_above_ceiling.max()
            cells.append(f"{box:.2f}" if box > 0 else "--")
            cells.append(f"$\\mathbf{{{verified:+.2f}}}$" if verified > 0 else f"${verified:+.2f}$")
        lines.append(f"{label_of(reaction)} & {latex(collider)} & " + " & ".join(cells) + " \\\\")
    (HERE / "table_strong_box.tex").write_text("\n".join(lines) + "\n\\bottomrule\n")
    out += macro("SCBoxTerms", str(len(cut.drop_duplicates(["reaction", "mechanism", "collider"]))))
    out += macro("SCBoxAll", str(len(table.drop_duplicates(["reaction", "mechanism", "collider"]))))
    out += macro("SCBoxMax", f"{cut.box_above_ceiling.max():.1f}")
    # the verified points of the cluster run above the limit: the text expects them only for H2O2 dissociation with
    # H2O, in every mechanism, and in Burke H2 and Glarborg 2018 only near the lowest temperature
    above_verified = table[table.verified_above_ceiling > 0]
    terms = set(map(tuple, above_verified[["reaction", "collider"]].drop_duplicates().to_numpy()))
    if terms != {("H2O2 -> OH + OH", "H2O")} or set(above_verified.mechanism) != set(mechanisms):
        raise SystemExit(f"the text expects verified points above the limit for H2O2 + H2O in every mechanism; the test "
                         f"finds {sorted(set(map(tuple, above_verified[['reaction', 'mechanism', 'collider']].to_numpy())))}")
    water_term = table[(table.reaction == "H2O2 -> OH + OH") & (table.collider == "H2O")]
    for n, prefix in zip(mechanisms, ("Gri", "Burke", "Glarborg")):
        mine = water_term[water_term.mechanism == n]
        out += macro(f"SCVer{prefix}Above", str(int(mine.verified_points_above.iloc[0])))
        out += macro(f"SCVer{prefix}Points", str(int(mine.verified_points.iloc[0])))
    for n in mechanisms:
        verified = pd.read_csv(sc.VERIFIED / f"{n.replace(' ', '_')}_verified.csv")
        row = verified[(verified.key == "H2O2 <=> OH + OH") & (verified.kind == "ln k0(Ar)")]
        if len(row) != 1 or parameters.anchor_K[row.parameter_row.iloc[0]] != 1000:
            raise SystemExit(f"{n}: the text expects one active parameter of H2O2 <=> OH + OH, ln k0(Ar) at 1000 K")
        if abs(row.verified_high.iloc[0] - row.allowed_high.iloc[0]) > 1e-6:
            raise SystemExit(f"{n}: the text expects the verified range of ln k0(Ar) of H2O2 <=> OH + OH to reach the "
                             "high end of its allowed range")
    gri_water = water_term[water_term.mechanism == "GRI-Mech 3.0"]
    out += macro("SCVerMax", f"{gri_water.verified_above_ceiling.max():.2f}")
    others_water = water_term[water_term.mechanism != "GRI-Mech 3.0"]
    others_above = others_water[others_water.verified_above_ceiling > 0]
    out += macro("SCVerOthersMax", f"{others_water.verified_above_ceiling.max():.2f}")
    out += macro("SCVerOthersLowK", f"{others_above.temperature_K.min():.0f}")
    out += macro("SCVerOthersTopK", f"{others_above.temperature_K.max():.0f}")
    # the same with the largest published Z_LJ of H2O2 (the limit is proportional to Z_LJ)
    with_largest_z = water_term.verified_above_ceiling - np.log(water_term.z_largest_over_run)
    out += macro("SCVerGriMaxZ", f"{with_largest_z[water_term.mechanism == 'GRI-Mech 3.0'].max():.2f}")
    others_with_z = with_largest_z[water_term.mechanism != "GRI-Mech 3.0"]
    if others_with_z.max() <= 0:
        raise SystemExit("the text expects verified points of Burke H2 and Glarborg 2018 above the limit with the "
                         "largest Z_LJ")
    others_above_z = water_term.loc[others_with_z[others_with_z > 0].index, "temperature_K"]
    out += macro("SCVerOthersMaxZ", f"{others_with_z.max():.2f}")
    out += macro("SCVerOthersLowKZ", f"{others_above_z.min():.0f}")
    out += macro("SCVerOthersTopKZ", f"{others_above_z.max():.0f}")
    gri_z = with_largest_z[water_term.mechanism == "GRI-Mech 3.0"]
    out += macro("SCVerGriLowKZ", f"{water_term.loc[gri_z[gri_z > 0].index, 'temperature_K'].min():.0f}")
    return out


def high_pressure_numbers():
    """Run the high-pressure test (reports/high_pressure_limit) in a process of its own, because it needs the job of
    the physical run with the laws. Return its macros and write table_high_k_inf.tex (ln k_inf less the theory value)
    and table_high_f_cent.tex (F_cent against its range from the theory). The checks stop the build when the results
    no longer support the text."""
    import os
    import sys
    from reports.high_pressure_limit import high_pressure_limit as hp
    subprocess.run([sys.executable, "-m", "reports.high_pressure_limit.high_pressure_limit"], cwd=rates.K_RANGES,
                   env=dict(os.environ, K_RANGES_JOB=str(hp.JOB)), check=True, capture_output=True, text=True)
    k = pd.read_csv(hp.OUT_K_INF)
    f = pd.read_csv(hp.OUT_F_CENT)
    check = pd.read_csv(hp.OUT_TROE_1979)
    mechanisms = ["GRI-Mech 3.0", "Burke H2", "Glarborg 2018"]
    shown = [1000.0, 2000.0, 3000.0]
    out = macro("HPShownT", ", ".join(f"{t:.0f}" for t in shown))
    signed = lambda v: f"${v:+.2f}$"

    # k_inf is not active: every verified point keeps the published value
    spread = (k.ln_k_inf_verified_high - k.ln_k_inf_published).abs().max()
    spread = max(spread, (k.ln_k_inf_verified_low - k.ln_k_inf_published).abs().max())
    if spread > 1e-9:
        raise SystemExit(f"the text expects k_inf at its published value at every verified point; the spread is {spread}")

    reactions = [("H + O2 <=> HO2", "ln_k_inf_sellevag_2008", "H + O$_2$ $\\rightarrow$ HO$_2$",
                  "Sellevåg et al.\\ 2008~\\cite{sellevag2008}", ["Burke H2", "Glarborg 2018"], []),
                 ("H2O2 <=> OH + OH", "ln_k_inf_troe_2011", "OH + OH $\\rightarrow$ H$_2$O$_2$",
                  "Troe 2011~\\cite{troe2011}", mechanisms, [("ln_k_inf_sellevag_2009", "Sellevåg et al.\\ 2009")])]
    lines = []
    for key, reference, text, reference_text, names, others in reactions:
        mine = k[k.rate_term == key]
        at = lambda frame, t: frame.loc[(frame.temperature_K - t).abs() < 1e-6].iloc[0]
        first_column = [text, f"relative to {reference_text}"]
        for position, name in enumerate(names):
            rows = [at(mine[mine.mechanism == name], t) for t in shown]
            label = first_column[position] if position < len(first_column) else ""
            lines.append(f"{label} & {name} & " + " & ".join(signed(r.ln_k_inf_published - r[reference]) for r in rows)
                         + " \\\\")
        for column, label in others:
            rows = [at(mine[mine.mechanism == names[0]], t) for t in shown]
            lines.append(f"& {label} & " + " & ".join(signed(r[column] - r[reference]) for r in rows) + " \\\\")
        box = [max(at(mine[mine.mechanism == n], t).ln_k_inf_box_high - at(mine[mine.mechanism == n], t)[reference]
                   for n in names) for t in shown]
        lines.append("& highest value in the allowed box & " + " & ".join(signed(v) for v in box) + " \\\\")
        rows = [at(mine[mine.mechanism == names[0]], t) for t in shown]
        lines.append("& $\\ZLJ$ (law A2) & " + " & ".join(signed(r.ln_z_lj - r[reference]) for r in rows) + " \\\\")
        if key != reactions[-1][0]:
            lines.append("\\midrule")
    (HERE / "table_high_k_inf.tex").write_text("\n".join(lines) + "\n\\bottomrule\n")

    # the numbers of the text on k_inf
    ho2 = k[(k.rate_term == "H + O2 <=> HO2") & k.ln_k_inf_sellevag_2008.notna()]
    above = ho2.ln_k_inf_published - ho2.ln_k_inf_sellevag_2008
    out += macro("HPHOtwoAboveMin", f"{np.exp(above.min()):.2f}") + macro("HPHOtwoAboveMax", f"{np.exp(above.max()):.2f}")
    out += macro("HPHOtwoZMin", f"{(ho2.ln_z_lj - ho2.ln_k_inf_sellevag_2008).min():.1f}")
    out += macro("HPHOtwoZMax", f"{(ho2.ln_z_lj - ho2.ln_k_inf_sellevag_2008).max():.1f}")
    oh = k[(k.rate_term == "H2O2 <=> OH + OH") & k.ln_k_inf_troe_2011.notna()]
    out += macro("HPOHZMin", f"{(oh.ln_z_lj - oh.ln_k_inf_troe_2011).min():.1f}")
    out += macro("HPOHZMax", f"{(oh.ln_z_lj - oh.ln_k_inf_troe_2011).max():.1f}")
    both = oh[oh.ln_k_inf_sellevag_2009.notna()]
    gap = both.ln_k_inf_sellevag_2009 - both.ln_k_inf_troe_2011
    out += macro("HPSellevagBelowMin", f"{-gap.max():.2f}") + macro("HPSellevagBelowMax", f"{-gap.min():.2f}")
    band = np.log(1.2)
    for name, prefix in (("Burke H2", "Burke"), ("Glarborg 2018", "Glarborg")):
        mine = oh[oh.mechanism == name]
        difference = mine.ln_k_inf_published - mine.ln_k_inf_troe_2011
        out += macro(f"HP{prefix}AboveK", f"{mine.temperature_K[difference > band].min():.0f}")
        out += macro(f"HP{prefix}FactorTop", f"{np.exp(difference.iloc[-1]):.1f}")
        if not (difference[mine.temperature_K > mine.temperature_K[difference > band].min()] > band).all():
            raise SystemExit(f"{name}: the text expects k_inf above the band of Troe 2011 at all higher temperatures")
    out += macro("HPTopK", f"{oh.temperature_K.max():.0f}")
    gri = oh[oh.mechanism == "GRI-Mech 3.0"]
    gri_troe = gri.ln_k_inf_published - gri.ln_k_inf_troe_2011
    if not (gri_troe < -band).all():
        raise SystemExit("the text expects the k_inf of GRI-Mech 3.0 below the band of Troe 2011 at every temperature")
    out += macro("HPGriBelowMin", f"{np.exp(-gri_troe.max()):.1f}") + macro("HPGriBelowMax", f"{np.exp(-gri_troe.min()):.1f}")

    # F_cent
    lines = []
    for key, text in (("H2O2 <=> OH + OH", "H$_2$O$_2$ $\\rightarrow$ OH + OH"), ("H + O2 <=> HO2", "H + O$_2$ $\\rightarrow$ HO$_2$")):
        mine = f[f.rate_term == key]
        for t in sorted(mine.temperature_K.unique())[:2]:
            at_t = mine[mine.temperature_K == t].set_index("mechanism")
            first = at_t.iloc[0]
            physical = (f"{first.f_cent_low_troe_ushakov_2011:.2f}--{first.f_cent_high:.2f}"
                        if np.isfinite(first.f_cent_high) else "--")
            published = " & ".join(f"{at_t.f_cent_published[n]:.2f}" if n in at_t.index else "--" for n in mechanisms)
            verified = []
            for n in ("Burke H2", "Glarborg 2018"):
                row = at_t.loc[n]
                active = abs(row.f_cent_verified_high - row.f_cent_verified_low) > 1e-9
                verified.append(f"{row.f_cent_verified_low:.2f}--{row.f_cent_verified_high:.2f}" if active else "--")
            allowed = f"{first.f_cent_allowed_low:.2f}--{first.f_cent_allowed_high:.2f}"
            lines.append(f"{text if t == min(mine.temperature_K) else ''} & {t:.0f} & {physical} & {published} & "
                         f"{allowed} & " + " & ".join(verified) + " \\\\")
    (HERE / "table_high_f_cent.tex").write_text("\n".join(lines) + "\n\\bottomrule\n")
    h2o2 = f[(f.rate_term == "H2O2 <=> OH + OH") & f.f_cent_high.notna()]
    gri_low = h2o2[(h2o2.mechanism == "GRI-Mech 3.0") & (h2o2.f_cent_published < h2o2.f_cent_low_troe_ushakov_2011)]
    if len(gri_low) != 1:
        raise SystemExit(f"the text expects one anchor of GRI-Mech 3.0 below the lower edge of F_cent; found {len(gri_low)}")
    gri_low = gri_low.iloc[0]
    out += macro("HPGriFcentK", f"{gri_low.temperature_K:.0f}")
    out += macro("HPGriFcent", f"{gri_low.f_cent_published:.2f}")
    out += macro("HPGriFcentLow", f"{gri_low.f_cent_low_troe_ushakov_2011:.2f}")
    out += macro("HPGriFcentLowTroe", f"{gri_low.f_cent_low_troe_2011:.2f}")
    sc_entry = next(e for e in __import__("yaml").safe_load(hp.THEORY.read_text())["strong_collision_center"]
                    if e["rate_term"] == "H2O2 <=> OH + OH")
    out += macro("HPFcentScTopK", f"{sc_entry['range_K'][1]:.0f}")
    beyond = f[(f.rate_term == "H2O2 <=> OH + OH") & (f.temperature_K > sc_entry["range_K"][1])]
    out += macro("HPFcentBeyondK", ", ".join(f"{t:.0f}" for t in sorted(beyond.temperature_K.unique())))
    out += macro("HPAllowedLowMin", f"{h2o2.f_cent_allowed_low.min():.2f}")
    out += macro("HPLowEdgeMin", f"{h2o2.f_cent_low_troe_ushakov_2011.min():.2f}")
    ho2_f = f[(f.rate_term == "H + O2 <=> HO2") & f.mechanism.isin(["Burke H2", "Glarborg 2018"])]
    first_anchor = ho2_f[ho2_f.temperature_K == ho2_f.temperature_K.min()]
    out += macro("HPHOtwoFcentHighLow", f"{first_anchor.f_cent_verified_high.max():.2f}")
    theory = __import__("yaml").safe_load(hp.THEORY.read_text())
    lowest_published = min(c["value"] - c["plus_minus"] for c in theory["center_factors"]
                           if c["rate_term"] == "H + O2 <=> HO2")
    if first_anchor.f_cent_verified_high.max() >= lowest_published:
        raise SystemExit("the text expects the verified F_cent of H + O2 at the first anchor below every published value")
    out += macro("HPHOtwoPublishedLowest", f"{lowest_published:.2f}")
    second_anchor = ho2_f[ho2_f.temperature_K == sorted(ho2_f.temperature_K.unique())[1]]
    out += macro("HPHOtwoSecondK", f"{second_anchor.temperature_K.iloc[0]:.0f}")
    out += macro("HPHOtwoSecondLow", f"{second_anchor.f_cent_verified_low.min():.2f}")
    out += macro("HPHOtwoSecondHigh", f"{second_anchor.f_cent_verified_high.max():.2f}")
    highest_published = max(c["value"] + c["plus_minus"] for c in theory["center_factors"]
                            if c["rate_term"] == "H + O2 <=> HO2")
    if not (second_anchor.f_cent_verified_low.min() <= highest_published
            and second_anchor.f_cent_verified_high.max() >= lowest_published):
        raise SystemExit("the text expects the verified F_cent of H + O2 at the second anchor to overlap the published values")
    at_rule = (np.isclose(first_anchor.f_cent_verified_low, first_anchor.f_cent_allowed_low).all()
               and np.isclose(second_anchor.f_cent_verified_high, second_anchor.f_cent_allowed_high).all())
    if not at_rule:
        raise SystemExit("the text expects the verified F_cent of H + O2 at the allowed low end at the first anchor and "
                         "at the allowed high end at the second anchor")
    out += macro("HPRuleLow", f"{first_anchor.f_cent_allowed_low.iloc[0]:.2f}")
    out += macro("HPRuleHigh", f"{second_anchor.f_cent_allowed_high.iloc[0]:.2f}")
    others = h2o2[h2o2.mechanism.isin(["Burke H2", "Glarborg 2018"])]
    if not ((others.f_cent_published >= others.f_cent_low_troe_ushakov_2011)
            & (others.f_cent_published <= others.f_cent_high)).all():
        raise SystemExit("the text expects the F_cent of H2O2 in Burke H2 and Glarborg 2018 inside the range")
    if not (gri_low.f_cent_published > gri_low.f_cent_low_troe_2011):
        raise SystemExit("the text expects the F_cent of GRI-Mech 3.0 above the lower edge of eq 3.6 of Troe 2011")

    # the general route of Troe 1979 against eq 3.7 of Troe 2011
    for t, name in ((300.0, "Low"), (1000.0, "Mid")):
        row = check[check.temperature_K == t].iloc[0]
        out += macro(f"HPTroeSeventyNine{name}", f"{row.f_cent_sc_troe_1979:.2f}")
        out += macro(f"HPTroeEleven{name}", f"{row.f_cent_sc_troe_2011_eq_3_7:.2f}")
    return out


def main():
    from minimal import job
    out = "% Written by build.py. Do not edit the numbers by hand.\n"
    gri_terms = rates.terms_of("GRI-Mech 3.0")
    burke_terms = rates.terms_of("Burke H2")
    glarborg_terms = rates.terms_of("Glarborg 2018")
    ea_cal = lambda ea: ea / 4184.0                      # J/kmol to cal/mol
    for prefix, terms in (("Gri", gri_terms), ("Burke", burke_terms), ("Glarborg", glarborg_terms)):
        for n, (a, b, ea) in zip(("One", "Two"), terms):
            out += macro(f"{prefix}A{n}", power(a * rates.SI_TO_CGS, 3))
            out += macro(f"{prefix}Ea{n}", f"{ea_cal(ea):,.0f}".replace(",", "{,}"))
            out += macro(f"{prefix}EaK{n}", f"{ea / rates.GAS_CONSTANT:,.0f}".replace(",", "{,}"))
    sigma, epsilon, mu = rates.lennard_jones()
    out += macro("SigmaAB", f"{sigma:.3f}") + macro("EpsilonAB", f"{epsilon:.1f}") + macro("ReducedMass", f"{mu:.2f}")
    crossing = rates.crossing_temperature("GRI-Mech 3.0")
    out += macro("CrossingK", f"{crossing:.0f}")
    out += macro("RatioAtHipplerEnd", f"{(rates.rate('GRI-Mech 3.0', [1680]) / rates.collision_rate([1680]))[0]:.2f}")
    t_top = float(pd.read_csv(RESULTS / "parameters" / "parameters.csv").anchor_K.max())   # the highest anchor
    k_gri, k_burke, z = rates.rate("GRI-Mech 3.0", [t_top])[0], rates.rate("Burke H2", [t_top])[0], \
        rates.collision_rate([t_top])[0]
    out += macro("TopK", f"{t_top:.0f}")
    out += macro("GriTop", power(k_gri)) + macro("ZTop", power(z)) + macro("RatioTop", f"{k_gri / z:.0f}")
    out += macro("GriTopMolecule", power(k_gri / AVOGADRO))
    out += macro("HardSphereTop", power(hard_sphere_rate([t_top])[0]))
    out += macro("RatioHardSphereTop", f"{k_gri / hard_sphere_rate([t_top])[0]:.0f}")
    out += macro("BurkeTop", power(k_burke)) + macro("GriOverBurkeTop", f"{k_gri / k_burke:.0f}")
    out += macro("BurkeOverZTop", f"{k_burke / z:.2f}")
    out += macro("SigmaFactor", f"{np.sqrt(k_gri / z):.1f}")
    grid = np.linspace(1000, 3000, 201)
    out += macro("GlarborgOverBurkeMax",
                 f"{np.max(np.abs(rates.rate('Glarborg 2018', grid) / rates.rate('Burke H2', grid) - 1)) * 100:.0f}")
    from scipy.optimize import brentq
    term_gap = lambda t: np.log(rates.term_values(gri_terms, [t])[0, 0]) - np.log(rates.term_values(gri_terms, [t])[1, 0])
    out += macro("TermCrossK", f"{brentq(term_gap, 500, 3000):.0f}")
    out += macro("GrowthAboveHippler", f"{(rates.rate('GRI-Mech 3.0', [3000]) / rates.rate('GRI-Mech 3.0', [1680]))[0]:.0f}")

    # the table of k, Z and k/Z
    lines = []
    for t in TABLE_TEMPERATURES:
        two = rates.term_values(gri_terms, [t])[:, 0]
        zt = rates.collision_rate([t])[0]
        lines.append(f"{t} & ${power(two[0])}$ & ${power(two[1])}$ & ${power(two.sum())}$ & ${power(zt)}$ & "
                     f"{two.sum() / zt:.2f} & ${power(rates.rate('Burke H2', [t])[0])}$ \\\\")
    (HERE / "table_rate.tex").write_text("\n".join(lines) + "\n\\bottomrule\n")

    # the screening of the physical run
    screening = pd.read_csv(RESULTS / "sensitivities" / "GRI-Mech_3.0_screening.csv")
    mine = screening[screening.key == rates.EQUATION].sort_values("anchor_K")
    out += macro("ScreenLargest", f"{mine.largest_linear_change.max():.2f}")
    out += macro("ActiveLimit", f"{job.setting(*ACTIVE_LIMIT_KEY):g}")
    parameters = pd.read_csv(RESULTS / "parameters" / "parameters.csv")
    top = parameters[(parameters.key == rates.EQUATION) & (parameters.anchor_K == parameters.anchor_K.max())].iloc[0]
    out += macro("AllowedHighTop", f"{top.allowed_high:.2f}")
    out += macro("GriLnTop", f"{top['GRI-Mech 3.0']:.2f}")
    out += macro("LnZTop", f"{np.log(z):.2f}")
    out += macro("AllowedHighOverZ", f"{np.exp(top.allowed_high) / z:.0f}")

    # the prior rows
    failing = prior_rows()
    out += macro("FixedRowsFailing", str(len(failing)))
    temps = [float(name.split(" at ")[-1].replace(" K", "")) for name, _ in failing]
    out += macro("FixedRowsLowestK", f"{min(temps):.0f}")
    given = json.loads(json.dumps(__import__("yaml").safe_load(rates.PRIORS_FILE.read_text())))
    out += macro("PriorTemperatures", ", ".join(f"{t:g}" for t in given["temperatures_K"]))

    # the simulation with the capped rate
    check = np.load(HERE / "capped_check.npz")
    published, capped, stored, u = (check["miss_published_rate"][:-1], check["miss_capped_rate"][:-1],
                                    check["miss_stored"], check["u"])
    n_points, n_measurements = published.shape
    out += macro("NPoints", str(n_points)) + macro("NMeasurements", str(n_measurements))
    out += macro("ReproduceLargest", power(np.nanmax(np.abs(published - stored)), 2))
    change = capped - published
    out += macro("ChangeLargest", power(np.nanmax(np.abs(change)), 2))
    out += macro("ChangeLargestPercentU", f"{np.nanmax(np.abs(change) / u) * 100:.2f}")
    out += macro("ChangeLargestPercentDelay", f"{(np.exp(np.nanmax(np.abs(change))) - 1) * 100:.2f}")
    out += macro("ChangeLargestPublishedPoint",
                 power(np.nanmax(np.abs(check["miss_capped_rate"][-1] - check["miss_published_rate"][-1])), 2))
    fit_stored = (np.abs(stored) <= u).all(axis=1)
    fit_published = (np.abs(published) <= u).all(axis=1)
    fit_capped = (np.abs(capped) <= u).all(axis=1)
    out += macro("AllFitStored", str(int(fit_stored.sum())))
    out += macro("AllFitPublished", str(int(fit_published.sum())))
    out += macro("AllFitCapped", str(int(fit_capped.sum())))
    fail_capped = np.abs(capped) > u
    fail_published = np.abs(published) > u
    out += macro("PairsFailCapped", str(int(fail_capped.sum())))
    out += macro("PairsFailPublished", str(int(fail_published.sum())))
    which = sorted(set(np.where(fail_capped | fail_published)[1]))
    out += macro("NFailingMeasurements", "one measurement" if len(which) == 1 else f"{len(which)} measurements")
    names = sorted({check["measurement_file"][j] for j in which})
    out += macro("FailingFiles", ", ".join(n.replace("_", r"\_") for n in names))
    margins = u[None, :] - np.abs(stored)
    if which:
        j = which[0]
        out += macro("FailT", f"{check['temperature_K'][j]:.0f}")
        out += macro("FailP", f"{check['pressure_Pa'][j] / 101325:.2f}")
        out += macro("FailMarginLow", power(margins[:, j][fail_capped[:, j]].min(), 2))
        out += macro("FailMarginHigh", power(margins[:, j][fail_capped[:, j]].max(), 2))
        excess = np.abs(capped[:, j]) - u[j]
        out += macro("FailExcessHigh", power(excess[fail_capped[:, j]].max(), 2))
        point = int(np.where(fail_capped[:, j])[0][0])
        delay, temperature, first_above = state_at_delay(point, int(check["measurement_rows"][j]), crossing)
        out += macro("FailPoint", str(point))
        out += macro("FailDelayUs", f"{delay * 1e6:.0f}")
        out += macro("FailTemperatureAtDelay", f"{temperature:.0f}")
        out += macro("FailMicrosecondsAbove", f"{(delay - first_above) * 1e6:.1f}")
    out += macro("SmallestMargin", power(margins.min(), 2))
    out += scan_numbers()
    out += z_numbers()
    out += strong_collision_numbers()
    out += high_pressure_numbers()
    (HERE / "numbers.tex").write_text(out)

    figure.main()
    # the figure of the verified points counts them again; its counts must be the numbers of the text
    # It runs in a process of its own, because it needs the job of the physical run with the laws, and this process
    # has imported the run code with the job of the earlier physical run.
    from reports.strong_collision import strong_collision as sc
    import ast
    import os
    import sys
    drawn = subprocess.run([sys.executable, "-m", "reports.gri_oh_h2o2_collision_limit.fig_strong_collision_points"],
                           cwd=rates.K_RANGES, env=dict(os.environ, K_RANGES_JOB=str(sc.JOB)), check=True,
                           capture_output=True, text=True)
    drawn = ast.literal_eval(drawn.stdout.strip().splitlines()[-1])
    with open(HERE / "numbers.tex", "a") as numbers:
        numbers.write(macro("SCZoomTopK", f"{drawn['zoom_top_K']:.0f}"))
        everywhere, least = drawn["above_everywhere"], drawn["least_excess"]
        if not everywhere["GRI-Mech 3.0"] or least["GRI-Mech 3.0"] <= 0 or everywhere["Burke H2"] \
                or everywhere["Glarborg 2018"] or any(drawn["above_again_K"][n] for n in ("Burke H2", "Glarborg 2018")):
            raise SystemExit(f"the caption expects every point of GRI-Mech 3.0 above the limit at every temperature and "
                             f"the points of the other two mechanisms above it only in the lowest interval: {drawn}")
        numbers.write(macro("SCGriLeast", f"{least['GRI-Mech 3.0']:.2f}"))
    water = pd.read_csv(sc.OUT).query("reaction == 'H2O2 -> OH + OH' and collider == 'H2O'")
    for name, (above, total) in drawn["counts"].items():
        mine = water[water.mechanism == name]
        if (above, total) != (int(mine.verified_points_above.iloc[0]), int(mine.verified_points.iloc[0])):
            raise SystemExit(f"{name}: the figure counts {above} of {total} verified points above the limit, the text "
                             f"{int(mine.verified_points_above.iloc[0])} of {int(mine.verified_points.iloc[0])}")
    latexmk = shutil.which("latexmk")
    subprocess.run([latexmk, "-pdf", "-interaction=nonstopmode", "-halt-on-error",
                    "gri_oh_h2o2_collision_limit.tex"], cwd=HERE, check=True)


if __name__ == "__main__":
    main()
