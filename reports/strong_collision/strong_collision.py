"""The strong-collision test of the low-pressure rate constants k0 of the polyatomic dissociations in the mechanisms
of the run. The dissociations and all molecular data are in data/molecular_constants.yaml; this file has no data of
its own.

The physics is in minimal/strong_collision.py, which law A4 of the run uses as well (minimal/priors.py). In short,
the limiting low-pressure rate constant of a thermal dissociation is (Troe, J. Phys. Chem. 83, 114 (1979), eq 1;
Troe, J. Chem. Phys. 66, 4758 (1977), eq 2.11):

    k0 = [M] beta_c Z_LJ {rho_vib,h(E0) kT / Q_vib} exp(-E0/kT) F_anh F_E F_rot F_rot,int F_corr

with the collision efficiency beta_c <= 1; with beta_c = 1 it is the strong-collision rate constant. Troe neglects
F_corr (1977, below eq 2.11), and so does this test. By the definition of F_E (1977 eq 2.7; 1979 eq 7),

    rho_vib,h(E0) kT F_E = integral from E0 to infinity of rho_vib,h(E) exp(-(E - E0)/kT) dE,

which the test calculates exactly for harmonic oscillators (a direct count of the states). Thus

    k0 / Z_LJ = beta_c x vibrational_part x F,    vibrational_part = exp(-E0/kT) / Q_vib x integral above,

with F = F_anh F_rot F_rot,int. The test makes an upper limit of F from the molecular data alone:
  F_rot     <= F_rot max (1979 eq 15a for a linear molecule, eq 15b for a nonlinear one). By eq 14, F_rot = F_rot max (I+/I)/(I+/I - 1 + F_rot max), which is not
               larger than F_rot max when I+/I >= 1. The central value of F_rot needs the long-range potential of the
               two fragments (1979 eqs 16-23); Troe leaves this choice to "the taste and effort of the user" and gives
               a factor of 2 uncertainty. The test does not use the central value.
  F_anh     = [(s - 1)/(s - 3/2)]^m (1977 eq 5.4; 1979 eq 11). Troe takes m as the number of oscillators that
               disappear in the dissociation (1979, text after eq 11) and states that m is uncertain. F_anh increases
               with m, so the test takes the largest value, m = s (every oscillator anharmonic). For m = 2 it uses the
               exact values of 1977 eq 5.3.
  F_rot,int  for each internal rotor, the largest of the hindered rotor (1977 eq 8.16), the free rotor (eq 8.17)
               and the torsional oscillator (eq 8.18).
A molecule with internal rotors has two treatments: every mode as a harmonic oscillator, and the rotors as rotors with
the other modes as oscillators; the limit is the larger (minimal/strong_collision.py, ceiling_parts). The test gives,
for each mechanism, collider and temperature:
  vibrational_part  = the vibrational part with every mode as a harmonic oscillator;
  needed_factor     = (k0 / Z_LJ) / vibrational_part, the F that the published k0 needs with beta_c = 1;
  upper_factor      = exp(ln_ceiling_over_Z) / vibrational_part, the upper limit of F on the same vibrational part;
  treatment         = the treatment that gives the limit;
  smallest_beta_c   = needed_factor / upper_factor; above 1, the k0 is larger than the strong-collision limit;
  ln_ceiling_over_Z = ln(vibrational_part x upper_factor), the strong-collision upper limit of ln(k0/Z_LJ). It is
                      negative: the limit is below the collision limit of law A2 by this amount;
  ln_box_largest_k0_over_Z = the largest ln(k0/Z_LJ) in the allowed box of the run (step 4);
  box_above_ceiling = ln_box_largest_k0_over_Z - ln_ceiling_over_Z; above 0, the strong-collision limit cuts the box;
  verified_above_ceiling = the same for the largest ln(k0/Z_LJ) over the verified points of the cluster run with
                      the laws (VERIFIED); above 0, the limit removes verified points;
  verified_points   = the number of verified points of the mechanism;
  verified_points_above = the number of verified points above the limit at one or more temperatures of the grid,
                      for the dissociation, the mechanism and the collider (the same value in each row of the term);
  z_largest_over_run = the largest Z_LJ over the published Lennard-Jones sets of the molecule (TRANSPORT_SETS),
                      divided by the Z_LJ of the run; smallest_beta_c_largest_Z = smallest_beta_c / z_largest_over_run,
                      the test with the largest Z_LJ.
k0 / Z_LJ comes from the collision-limit rows of the run (law A2 of minimal/priors.py, the same Z_LJ), in the direction
of the dissociation. The diatomic dissociations (H2, O2, OH) are not in the test: the factorized theory is for
polyatomic molecules, and F_anh of eq 11 is not defined for s = 1.

The test also checks the state count against Troe's own strong-collision values for M = Ar (troe_1977_table_1.yaml):
with his frequencies, his E0, his (s, m) and his F_rot and F_rot,int it calculates k0^sc/([Ar] exp(-E0/kT)).

Run (from k_ranges):  python -m reports.strong_collision.strong_collision
It writes strong_collision.csv in this folder and prints the tables.
"""
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from minimal.strong_collision import (CM_PER_KJ_PER_MOL, SECOND_RADIATION_CONSTANT_CM_K, anharmonicity_factor,
                                      ceiling_parts, constants_of, disappearing_oscillators, frequencies_of, harmonic_counts,
                                      threshold_energy, vibrational_part)

HERE = Path(__file__).resolve().parent
K_RANGES = HERE.parents[1]
CONSTANTS = K_RANGES / "data" / "molecular_constants.yaml"
TROE_TABLE = HERE / "troe_1977_table_1.yaml"
OUT = HERE / "strong_collision.csv"
JOB = K_RANGES / "minimal" / "jobs" / "physical_laws.yaml"     # the law settings and the step-4 parameters
# The verified points of the cluster run with the laws on the whole temperature range (the same step-4 parameters).
VERIFIED = K_RANGES / "results_physical_laws" / "minimal"
# The distinct Lennard-Jones parameter sets of OH, HO2 and H2O2 in the transport files of published mechanisms
# (z_uncertainty.py of the GRI report); the test repeats the limit with the largest Z_LJ over these sets.
TRANSPORT_SETS = K_RANGES / "reports" / "gri_oh_h2o2_collision_limit" / "transport_sets.csv"
LAWS = K_RANGES / "data" / "priors_laws.yaml"
KJ_PER_KCAL = 4.184
SHOWN_K = [1000, 1250, 1500, 2000, 2550, 3060]


def mechanism_rows(rate_term, direction, verified_folder=None):
    """Return a table of ln(k0 / Z_LJ) of the rate term (rate_term, direction) for each mechanism, collider and
    temperature of the law grid: at the published parameters, the largest value in the allowed box of step 4, and the
    largest value over the verified points in verified_folder (VERIFIED when it is None; nan when the mechanism has no
    verified points there), and the
    values at each verified point (column verified_values, an array). All come from the collision-limit rows G p - h
    of the run (minimal/priors.py)."""
    os.environ["K_RANGES_JOB"] = str(JOB)
    from minimal import fit_test, job, priors
    if Path(job.FILE).resolve() != JOB.resolve():
        # the run code reads its job once, at the first import; another job gives other law temperatures and files
        raise RuntimeError(f"the run code was imported with the job {job.FILE}, not {JOB}; run this module in a "
                           "process of its own")
    folder = VERIFIED if verified_folder is None else Path(verified_folder)
    parameters = pd.read_csv(job.RESULTS / "parameters" / "parameters.csv")
    names = list(parameters.columns[parameters.columns.get_loc("units") + 1:parameters.columns.get_loc("mechanisms")])
    rows = []
    prefix = f"collision limit: {rate_term}, ln k0("
    for name in names:
        own = parameters[parameters[name].notna()]
        found = priors.rows_of(name, parameters, own.index.to_numpy(), own[name])
        G, h = np.asarray(found.G), np.asarray(found.h)
        published = own[name].to_numpy(dtype=float)
        low = own.allowed_low.fillna(own[name]).to_numpy(dtype=float)
        high = own.allowed_high.fillna(own[name]).to_numpy(dtype=float)
        at_published = G @ published - h
        box_largest = np.maximum(G * low, G * high).sum(axis=1) - h
        verified_values = np.zeros((0, len(h)))
        stem = name.replace(" ", "_")
        if (folder / f"{stem}_verified_points.npz").exists():
            group_rows = np.load(folder / f"{stem}_group.npz")["parameter_rows"]
            saved = np.load(folder / f"{stem}_verified_points.npz")
            points = saved["point"][saved["counts"]]              # only the points that count as verified
            full = np.array([fit_test.point_of(parameters, name, group_rows, point).loc[own.index].to_numpy(float)
                             for point in points])
            verified_values = full @ G.T - h
        verified_largest = verified_values.max(axis=0) if len(verified_values) else np.full(len(h), np.nan)
        for index, (law, temperature, value, largest, verified) in enumerate(zip(
                found.laws, found.temperatures, at_published, box_largest, verified_largest)):
            if isinstance(law, str) and law.startswith(prefix) and law.endswith(f", {direction}"):
                collider = law[len(prefix):law.index(")", len(prefix))]
                rows.append({"mechanism": name, "collider": collider, "temperature_K": float(temperature),
                             "ln_k0_over_Z": float(value), "ln_box_largest_k0_over_Z": float(largest),
                             "ln_verified_largest_k0_over_Z": float(verified),
                             "verified_values": verified_values[:, index]})
    return pd.DataFrame(rows)


def molar_mass(formula):
    """Return the molar mass (kg/kmol) of a formula such as H2O2 or Ar, from the atomic weights of Cantera."""
    import cantera as ct
    return sum(ct.Element(symbol).weight * int(count or 1)
               for symbol, count in re.findall(r"([A-Z][a-z]?)(\d*)", formula))


def largest_collision_ratio(molecule, colliders, temperatures):
    """Return a table of Z_LJ(molecule, collider) with the Lennard-Jones set of the molecule that gives the largest
    value, over Z_LJ with the set of the run, for each collider and temperature: one row for each, with the columns
    collider, temperature_K and z_largest_over_run. The sets of the molecule come from TRANSPORT_SETS; the collider
    keeps the set of the run. Without a set of the molecule in TRANSPORT_SETS the ratio is 1."""
    from minimal.priors import ln_collision_rate
    run = {name.upper(): value for name, value in yaml.safe_load(LAWS.read_text())["lennard_jones"].items()}
    sets = pd.read_csv(TRANSPORT_SETS)
    columns = [f"{molecule}_epsilon_K", f"{molecule}_sigma_A"]
    choices = sets[columns].drop_duplicates().to_numpy() if all(c in sets for c in columns) else np.zeros((0, 2))
    t = np.asarray(sorted(temperatures), dtype=float)
    rows = []
    for collider in colliders:
        masses = {molecule: molar_mass(molecule), collider: molar_mass(collider)}
        lennard_jones = {molecule: run[molecule.upper()], collider: run[collider.upper()]}
        base = ln_collision_rate((molecule, collider), t, lennard_jones, masses)
        largest = base.copy()
        for epsilon, sigma in choices:
            other = dict(lennard_jones, **{molecule: {"sigma_angstrom": sigma, "epsilon_over_k_K": epsilon}})
            largest = np.maximum(largest, ln_collision_rate((molecule, collider), t, other, masses))
        rows += [{"collider": collider, "temperature_K": temperature, "z_largest_over_run": ratio}
                 for temperature, ratio in zip(t, np.exp(largest - base))]
    return pd.DataFrame(rows)


def check_against_troe(entry):
    """Return a table of Troe's k0^sc/([Ar] exp(-E0/kT)) (1977, Table I) and the same quantity from his frequencies,
    his E0, his (s, m), his F_rot and F_rot,int, and his Z_LJ, with the exact count in place of his rho kT F_E / Q_vib:
    one row for each temperature, with the columns temperature_K, troe, this_count, ratio, q_vib_troe and q_vib."""
    s, m = entry["s_m"]
    e0 = entry["e0_kcal_per_mol"] * KJ_PER_KCAL * CM_PER_KJ_PER_MOL
    counts = harmonic_counts(tuple(entry["frequencies_cm"]), int(e0) + 60000)
    rows = []
    for t, troe in entry["temperatures"].items():
        part, q_vib, _ = vibrational_part(counts, e0, float(t))
        kt = float(t) / SECOND_RADIATION_CONSTANT_CM_K
        mine = (troe["Z_over_Ar"] * part * np.exp(e0 / kt) * anharmonicity_factor(s, m) * troe["F_rot"]
                * troe["F_rot_int"])
        rows.append({"temperature_K": float(t), "troe": troe["k0_sc"], "this_count": mine,
                     "ratio": mine / troe["k0_sc"], "q_vib_troe": troe["Q_vib"], "q_vib": q_vib})
    return pd.DataFrame(rows)


def troe_checks():
    """Return the check of check_against_troe for every molecule of TROE_TABLE, with a column molecule."""
    troe_table = yaml.safe_load(TROE_TABLE.read_text())
    return pd.concat([check_against_troe(entry).assign(molecule=name) for name, entry in troe_table.items()],
                     ignore_index=True)


def test_dissociation(dissociation, constants, troe_table):
    """Return the table of the test for one dissociation and print its summary."""
    name = dissociation["molecule"]
    products = dissociation["products"]
    molecules = constants["molecules"]
    frequencies = frequencies_of(name, molecules)
    e0 = threshold_energy(dissociation, constants)
    e0_kj = e0 / CM_PER_KJ_PER_MOL
    label = f"{name} -> " + " + ".join(" + ".join([p] * n) for p, n in products.items())
    m = disappearing_oscillators(name, products, molecules)
    print(f"\n=== {label}: E0 {e0_kj:.2f} kJ/mol ({e0:.0f} cm-1), s = {len(frequencies)}; Troe's rule gives m = {m}, "
          f"the limit takes m = s")
    if name in troe_table:
        print("  check against Troe 1977, Table I (M = Ar):")
        for row in check_against_troe(troe_table[name]).itertuples():
            print(f"    {row.temperature_K:6.0f} K: Troe {row.troe:.2g}, this count {row.this_count:.3g} "
                  f"(ratio {row.ratio:.2f}); Q_vib Troe {row.q_vib_troe}, this count {row.q_vib:.3f}")

    table = mechanism_rows(dissociation["rate_term"], dissociation["direction"])
    top_kt = table.temperature_K.max() / SECOND_RADIATION_CONSTANT_CM_K
    counts = harmonic_counts(tuple(frequencies), int(e0) + int(60 * top_kt))
    temperatures = sorted(table.temperature_K.unique())
    limits = ceiling_parts(dissociation, constants, temperatures)
    best = limits.loc[limits.groupby("temperature_K").ln_ceiling.idxmax()].set_index("temperature_K")
    parts, upper, treatment = {}, {}, {}
    for t in temperatures:
        parts[t] = vibrational_part(counts, e0, t)[0]
        upper[t] = np.exp(best.ln_ceiling[t]) / parts[t]
        treatment[t] = best.treatment[t]
    table.insert(0, "reaction", label)
    table["vibrational_part"] = table.temperature_K.map(parts)
    table["needed_factor"] = np.exp(table.ln_k0_over_Z) / table.vibrational_part
    table["upper_factor"] = table.temperature_K.map(upper)
    table["treatment"] = table.temperature_K.map(treatment)
    table["smallest_beta_c"] = table.needed_factor / table.upper_factor
    table["ln_ceiling_over_Z"] = np.log(table.vibrational_part * table.upper_factor)
    table["box_above_ceiling"] = table.ln_box_largest_k0_over_Z - table.ln_ceiling_over_Z
    table["verified_above_ceiling"] = table.ln_verified_largest_k0_over_Z - table.ln_ceiling_over_Z
    table["verified_points"] = table.verified_values.map(len)
    above = [v > c for v, c in zip(table.verified_values, table.ln_ceiling_over_Z)]
    table["verified_points_above"] = 0
    for rows in table.groupby(["mechanism", "collider"]).groups.values():
        # a point counts when it is above the limit at one or more temperatures of the term
        above_any = np.any([above[table.index.get_loc(i)] for i in rows], axis=0)
        table.loc[rows, "verified_points_above"] = int(np.sum(above_any))
    table = table.drop(columns="verified_values")
    ratios = largest_collision_ratio(name, sorted(table.collider.unique()), table.temperature_K.unique())
    table = table.merge(ratios, on=["collider", "temperature_K"], how="left")
    table["smallest_beta_c_largest_Z"] = table.smallest_beta_c / table.z_largest_over_run

    print("  upper limit of F_anh F_rot F_rot,int: " + ", ".join(
        f"{t:.0f} K {upper[t]:.3g}" for t in SHOWN_K if t in upper))
    print("  the strong-collision limit is below Z_LJ by (in ln k): " + ", ".join(
        f"{t:.0f} K {-np.log(parts[t] * upper[t]):.1f}" for t in SHOWN_K if t in upper))
    shown = table[table.temperature_K.isin(SHOWN_K)]
    print("  smallest beta_c that each published k0 needs (above 1: larger than the strong-collision limit):")
    print(shown.pivot_table(index=["collider", "mechanism"], columns="temperature_K", values="smallest_beta_c")
          .to_string(float_format=lambda v: f"{v:8.3g}"))
    print("  largest ln(k0/Z) of the allowed box less the limit (above 0: the limit cuts the box):")
    print(shown.pivot_table(index=["collider", "mechanism"], columns="temperature_K", values="box_above_ceiling")
          .to_string(float_format=lambda v: f"{v:8.2f}"))
    return table


def main():
    constants = constants_of(CONSTANTS)
    troe_table = yaml.safe_load(TROE_TABLE.read_text())
    every = pd.concat([test_dissociation(d, constants, troe_table) for d in constants["dissociations"]],
                      ignore_index=True)
    every.to_csv(OUT, index=False, float_format="%.6g")
    print("\nterms above the strong-collision limit at the published parameters:")
    above = every[every.smallest_beta_c > 1]
    if above.empty:
        print("  none")
    for (reaction, mechanism, collider), rows in above.groupby(["reaction", "mechanism", "collider"]):
        print(f"  {reaction}, {mechanism}, M = {collider}: {rows.temperature_K.min():.0f} to "
              f"{rows.temperature_K.max():.0f} K, smallest beta_c up to {rows.smallest_beta_c.max():.2f}")
    print("the same with the largest Z_LJ over the published Lennard-Jones sets of the molecule:")
    above = every[every.smallest_beta_c_largest_Z > 1]
    if above.empty:
        print("  none")
    for (reaction, mechanism, collider), rows in above.groupby(["reaction", "mechanism", "collider"]):
        print(f"  {reaction}, {mechanism}, M = {collider}: {rows.temperature_K.min():.0f} to "
              f"{rows.temperature_K.max():.0f} K, smallest beta_c up to {rows.smallest_beta_c_largest_Z.max():.2f} "
              f"(Z_LJ {rows.z_largest_over_run.min():.2f} to {rows.z_largest_over_run.max():.2f} times that of "
              f"the run)")
    print("terms whose allowed box reaches above the strong-collision limit:")
    cut = every[every.box_above_ceiling > 0]
    if cut.empty:
        print("  none")
    for (reaction, mechanism, collider), rows in cut.groupby(["reaction", "mechanism", "collider"]):
        print(f"  {reaction}, {mechanism}, M = {collider}: {rows.temperature_K.min():.0f} to "
              f"{rows.temperature_K.max():.0f} K, by up to {rows.box_above_ceiling.max():.2f} in ln k")
    print("terms with verified points above the strong-collision limit:")
    removed = every[every.verified_above_ceiling > 0]
    if removed.empty:
        print(f"  none; the closest is {-every.verified_above_ceiling.max():.2f} in ln k below the limit")
    for (reaction, mechanism, collider), rows in removed.groupby(["reaction", "mechanism", "collider"]):
        print(f"  {reaction}, {mechanism}, M = {collider}: {rows.temperature_K.min():.0f} to "
              f"{rows.temperature_K.max():.0f} K, by up to {rows.verified_above_ceiling.max():.2f} in ln k")


if __name__ == "__main__":
    main()
