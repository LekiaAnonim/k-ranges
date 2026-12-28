"""The high-pressure test of the falloff reactions: k_inf and F_cent against the published theory.

The run has two falloff reactions: H + O2 <=> HO2 (Burke H2 and Glarborg 2018; GRI-Mech 3.0 writes it as a
termolecular reaction) and H2O2 <=> OH + OH (all three mechanisms). This test compares their high-pressure rate
constants k_inf and their center broadening factors F_cent with the values that theory papers give
(theory_values.yaml). It reads the run and changes nothing in it.

The high-pressure rate constant. The test compares k_inf in the direction of the association (H + O2 -> HO2 and
OH + OH -> H2O2), in cm3 mol-1 s-1, at each temperature of the law grid of the run. The run code gives ln k_inf in
that direction as A p + b (minimal/priors.py, linear_ln_k); for H2O2 the reverse direction uses Kc from the ATcT
enthalpies of the run. The test gives this value at the published parameters, its lowest and highest values in the
allowed box of step 4, and its lowest and highest values over the verified points of the cluster run. It compares
them with:
  - the collision rate constant Z_LJ of the two reactants, which is the limit of law A2 in the run;
  - the theory values of k_inf: Sellevag et al. 2008 (H + O2), Sellevag et al. 2009 and Troe 2011 (OH + OH).
The theory values are estimates with an uncertainty, not limits. Georgievskii and Klippenstein (2005) give the
long-range capture rate, which is an upper limit of k_inf only where the long-range potential holds: by their
Sec. IV, at about 10-100 K. The test does not use it at 1000-3065 K.

The center broadening factor. F_cent = F_cent^SC F_cent^WC (Troe 1979, eq 78; Troe and Ushakov 2011, eq 7.1). With a
collision efficiency beta_c <= 1, F_cent^WC lies between 0.61 and 1 (Troe and Ushakov 2011, eq 7.1), or between 0.42
and 1 with eq 3.6 of Troe 2011. Thus F_cent lies between 0.61 F_cent^SC (or 0.42 F_cent^SC) and F_cent^SC. F_cent^SC
comes from a calculation of the falloff curve of the molecule itself: for H2O2, Troe 2011 (eq 3.7) gives it over
200-1500 K. The folder has no F_cent^SC of HO2; for H + O2 the test gives the center factors of the master-equation
calculations of Sellevag et al. 2008. The general route of Troe 1979 (F_cent^SC from the Kassel parameters S_K and
B_K, eqs 59, 65, 66 and 72-75) does not reproduce eq 3.7 of Troe 2011 for H2O2; troe_1979_check shows the
difference, and the test does not use that route.

Run from k_ranges in a process of its own (the run code reads its job once, at the first import):
    python -m reports.high_pressure_limit.high_pressure_limit
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
K_RANGES = HERE.parents[1]
JOB = K_RANGES / "minimal" / "jobs" / "physical_laws.yaml"       # the job of the cluster run with laws A1-A3
VERIFIED = K_RANGES / "results_physical_laws" / "minimal"         # the verified points of that run
THEORY = HERE / "theory_values.yaml"
CONSTANTS = K_RANGES / "data" / "molecular_constants.yaml"
OUT_K_INF = HERE / "k_inf_test.csv"
OUT_F_CENT = HERE / "f_cent_test.csv"
OUT_TROE_1979 = HERE / "troe_1979_check.csv"
AVOGADRO = 6.02214076e23
CHECK_TEMPERATURES_K = [1000.0, 2000.0, 3000.0]
CANTERA_AGREEMENT = 1e-6          # the largest difference in ln k between the run rows and Cantera


def run_modules():
    """Return the run modules job, priors, fit_test and parameter_space after a check that they read JOB."""
    os.environ["K_RANGES_JOB"] = str(JOB)
    from minimal import fit_test, job, priors
    from minimal import parameter_space as space
    if Path(job.FILE).resolve() != JOB.resolve():
        raise RuntimeError(f"the run code was imported with the job {job.FILE}, not {JOB}; run this module in a "
                           "process of its own")
    return job, priors, fit_test, space


def ln_theory_k_inf(entry, temperatures):
    """Return ln k_inf (cm3 mol-1 s-1) of a theory entry of theory_values.yaml at the temperatures."""
    t = np.asarray(temperatures, dtype=float)
    k = sum(term["coefficient"] * (t / term["reference_K"]) ** term["exponent"] * np.exp(-term["activation_K"] / t)
            for term in entry["terms"])
    return np.log(k * AVOGADRO)


def strong_collision_center(entry, temperatures):
    """Return F_cent^SC = 1 - one_minus exp[-(T - offset_K)/scale_K] (Troe 2011, eq 3.7) at the temperatures."""
    t = np.asarray(temperatures, dtype=float)
    return 1.0 - entry["one_minus"] * np.exp(-(t - entry["offset_K"]) / entry["scale_K"])


def association_direction(key, gas, priors):
    """Return the direction of a rate term in which its reactant side has two species."""
    for direction in ("forward", "reverse"):
        if len(priors.term_species(key, "ln k_inf", direction, gas)) == 2:
            return direction
    raise ValueError(f"{key} has no direction with two reactants")


def verified_points(name, parameters, own, fit_test):
    """Return the verified points of a mechanism that count (one row for each), on the rows of own; an empty array
    when the folder VERIFIED has no verified points of the mechanism."""
    stem = name.replace(" ", "_")
    if not (VERIFIED / f"{stem}_verified_points.npz").exists():
        return np.zeros((0, len(own)))
    group_rows = np.load(VERIFIED / f"{stem}_group.npz")["parameter_rows"]
    saved = np.load(VERIFIED / f"{stem}_verified_points.npz")
    points = saved["point"][saved["counts"]]
    return np.array([fit_test.point_of(parameters, name, group_rows, point).loc[own.index].to_numpy(float)
                     for point in points])


def cantera_ln_k_inf(gas, key, direction, key_reactions, temperatures):
    """Return ln k_inf (cm3 mol-1 s-1 or s-1) of a falloff reaction from Cantera, in a direction of its key: the
    high-pressure Arrhenius form, and for the reverse direction the forward value over Kc."""
    index, written = key_reactions[key][0]
    reaction = gas.reaction(index)
    reactants, products = sum(reaction.reactants.values()), sum(reaction.products.values())
    values = []
    for t in temperatures:
        gas.TP = t, 101325.0
        k = reaction.rate.high_rate(t) * 1e3 ** (reactants - 1)            # from kmol and m3 to mol and cm3
        if (direction == "forward") != (written == 1):
            k /= gas.equilibrium_constants[index] * 1e-3 ** (products - reactants)   # Kc in mol and cm3
        values.append(np.log(k))
    return np.array(values)


def k_inf_table(theory):
    """Return the table of ln k_inf in the direction of the association for each mechanism, falloff reaction and
    temperature of the law grid, with Z_LJ and the theory values."""
    job, priors, fit_test, space = run_modules()
    parameters = pd.read_csv(job.RESULTS / "parameters" / "parameters.csv")
    names = list(parameters.columns[parameters.columns.get_loc("units") + 1:parameters.columns.get_loc("mechanisms")])
    given = yaml.safe_load(Path(priors.PRIORS_FILE).read_text())
    temperatures = priors.law_temperatures(given)
    rows = []
    for name in names:
        own = parameters[parameters[name].notna()]
        context = priors.context_of(name, parameters, own.index.to_numpy(), own[name])
        gas = context["gas"]
        choices = priors.lennard_jones_choices(given, gas)
        molar_masses = dict(zip(gas.species_names, gas.molecular_weights))
        points = verified_points(name, parameters, own, fit_test)
        published = own[name].to_numpy(dtype=float)
        low = own.allowed_low.fillna(own[name]).to_numpy(dtype=float)
        high = own.allowed_high.fillna(own[name]).to_numpy(dtype=float)
        for key in own.key[own.kind == "ln k_inf"].unique():
            direction = association_direction(key, gas, priors)
            A, b, _ = priors.linear_ln_k(context, key, "ln k_inf", direction, temperatures)
            at_published = A @ published + b
            check_t = np.array(CHECK_TEMPERATURES_K)
            A_check, b_check, _ = priors.linear_ln_k(context, key, "ln k_inf", direction, check_t)
            difference = np.abs(A_check @ published + b_check
                                - cantera_ln_k_inf(gas, key, direction, context["key_reactions"], check_t))
            if difference.max() > CANTERA_AGREEMENT:
                raise RuntimeError(f"{name}, {key}: the run rows and Cantera differ by {difference.max():.2e} in ln k")
            box_low = np.minimum(A * low, A * high).sum(axis=1) + b
            box_high = np.maximum(A * low, A * high).sum(axis=1) + b
            values = points @ A.T + b if len(points) else np.full((1, len(temperatures)), np.nan)
            pair = priors.term_species(key, "ln k_inf", direction, gas)
            ln_z = priors.ln_largest_collision_rate(pair, temperatures, choices, molar_masses)
            for j, t in enumerate(temperatures):
                row = {"mechanism": name, "rate_term": key, "association": " + ".join(pair), "temperature_K": t,
                       "ln_k_inf_published": at_published[j], "ln_k_inf_box_low": box_low[j],
                       "ln_k_inf_box_high": box_high[j], "ln_k_inf_verified_low": np.nanmin(values[:, j]),
                       "ln_k_inf_verified_high": np.nanmax(values[:, j]), "verified_points": len(points),
                       "ln_z_lj": ln_z[j]}
                for entry in theory["k_inf"]:
                    if entry["rate_term"] == key:
                        label = entry["source"].split(",")[0].lower().replace(" ", "_")
                        inside = entry["range_K"][0] <= t <= entry["range_K"][1]
                        row[f"ln_k_inf_{label}"] = ln_theory_k_inf(entry, [t])[0] if inside else np.nan
                rows.append(row)
    return pd.DataFrame(rows)


def f_cent_table(theory):
    """Return the table of F_cent at the anchor temperatures of each mechanism: the published value, the allowed
    range of step 4, the range over the verified points, and the range F_cent^WC,lowest F_cent^SC to F_cent^SC where
    a strong-collision center factor is available."""
    job, priors, fit_test, space = run_modules()
    parameters = pd.read_csv(job.RESULTS / "parameters" / "parameters.csv")
    names = list(parameters.columns[parameters.columns.get_loc("units") + 1:parameters.columns.get_loc("mechanisms")])
    weak = theory["weak_collision_factor"]
    rows = []
    for name in names:
        own = parameters[parameters[name].notna()]
        points = verified_points(name, parameters, own, fit_test)
        for position, (index, parameter) in enumerate(own.iterrows()):
            if parameter.kind != "F_cent":
                continue
            t = float(parameter.anchor_K)
            row = {"mechanism": name, "rate_term": parameter.key, "temperature_K": t,
                   "f_cent_published": float(parameter[name]), "f_cent_allowed_low": float(parameter.allowed_low),
                   "f_cent_allowed_high": float(parameter.allowed_high),
                   "f_cent_verified_low": points[:, position].min() if len(points) else np.nan,
                   "f_cent_verified_high": points[:, position].max() if len(points) else np.nan,
                   "f_cent_sc": np.nan, "f_cent_sc_outside_range": np.nan}
            for entry in theory["strong_collision_center"]:
                if entry["rate_term"] == parameter.key:
                    value = strong_collision_center(entry, [t])[0]
                    inside = entry["range_K"][0] <= t <= entry["range_K"][1]
                    row["f_cent_sc" if inside else "f_cent_sc_outside_range"] = value
            sc = row["f_cent_sc"]
            row["f_cent_low_troe_ushakov_2011"] = weak["troe_ushakov_2011_lowest"] * sc
            row["f_cent_low_troe_2011"] = weak["troe_2011_lowest"] * sc
            row["f_cent_high"] = sc
            rows.append(row)
    return pd.DataFrame(rows)


def troe_1979_check(theory, temperatures=(300.0, 500.0, 700.0, 1000.0, 1500.0)):
    """Return F_cent^SC of H2O2 from the general route of Troe 1979 next to eq 3.7 of Troe 2011.

    The route: S_K from eq 59, E_a,inf = E0 + S_K kT - U_int, with E_a,inf of the k_inf of Troe 2011 (Table 2(b),
    k_inf = 1.0e15 (T/1000 K)^0.9 exp(-E0/RT), thus E_a,inf = E0 + 0.9 kT); B_K from eqs 65 and 66,
    B_K = (S_K - 1)/(s - 1) (E0 + a(E0) E_z)/kT; F_cent^SC from eqs 72-75. U_int is the thermal energy of the harmonic
    oscillators and of the classical rotation (3/2 kT) of H2O2."""
    from minimal import strong_collision as sc
    constants = sc.constants_of(CONSTANTS)
    dissociation = next(d for d in constants["dissociations"] if d["molecule"] == "H2O2")
    frequencies = np.asarray(sc.frequencies_of("H2O2", constants["molecules"]), dtype=float)
    e0 = sc.threshold_energy(dissociation, constants)
    s, e_z = len(frequencies), 0.5 * frequencies.sum()
    a = sc.whitten_rabinovitch_a(e0, frequencies)
    entry = next(e for e in theory["strong_collision_center"] if e["rate_term"] == "H2O2 <=> OH + OH")
    rows = []
    for t in temperatures:
        kt = t / sc.SECOND_RADIATION_CONSTANT_CM_K
        u_int = np.sum(frequencies / np.expm1(frequencies / kt)) + 1.5 * kt
        s_k = (0.9 * kt + u_int) / kt
        b_k = (s_k - 1) / (s - 1) * (e0 + a * e_z) / kt
        f1 = 1.32 * np.exp(-s_k / 4.2) - 0.32 * np.exp(-s_k / 1.4)
        f2 = 1 - np.exp(-s_k / 30)
        f3 = 7.5 + 0.43 * s_k
        general = f1 + f2 * np.exp(-b_k / 19.5) + (1 - f1 - f2) * np.exp(-2.3 * (b_k / f3) ** 1.5)
        rows.append({"temperature_K": t, "s_k": s_k, "b_k": b_k, "f_cent_sc_troe_1979": general,
                     "f_cent_sc_troe_2011_eq_3_7": strong_collision_center(entry, [t])[0]})
    return pd.DataFrame(rows)


def main():
    theory = yaml.safe_load(THEORY.read_text())
    k_inf = k_inf_table(theory)
    f_cent = f_cent_table(theory)
    check = troe_1979_check(theory)
    k_inf.to_csv(OUT_K_INF, index=False)
    f_cent.to_csv(OUT_F_CENT, index=False)
    check.to_csv(OUT_TROE_1979, index=False)
    print(f"wrote {OUT_K_INF.name} ({len(k_inf)} rows), {OUT_F_CENT.name} ({len(f_cent)} rows), "
          f"{OUT_TROE_1979.name} ({len(check)} rows)")


if __name__ == "__main__":
    main()
