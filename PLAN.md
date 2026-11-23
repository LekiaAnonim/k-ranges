# Plan: the range of k that fits the measurements

## The question

For each reaction, find the range of its rate constant k for which the model fits every measurement of the group.
The group is the largest set of measurements that fit together (step 8a).

## The approach

1. **The measurement core.** The parameters are only the reactions of the measured system. Core species contain
   only the elements of the measured mixtures (H and O), and the bath gases (Ar, N₂). Core reactions have only
   core species as reactants and products. We remove all other reactions from each mechanism. Thus a reaction that
   is not part of the measured chemistry cannot move to fit the data.
2. **Only the rate parameters move.** The parameters are the absolute ln k of each core reaction at three anchor
   temperatures (1000, 1437 and 2554 K, equal steps in 1/T over the temperatures of the data), in the direction of
   its key. At every temperature, ln k is the own ln k of the mechanism plus one change of Arrhenius form,
   Δα + Δn ln T − Δε/T. The change goes through (parameter − own value) at the three anchors. Thus each
   mechanism keeps the shape of its own k(T), and at its own point it gives its own k exactly. Cantera applies
   the change to A, n and Ea of each reaction of the rate, thus the simulation needs no special rate code.

   The change also holds above 2554 K, where the gas goes during ignition (up to 2969 K for Slack 1977). A cubic
   through four anchors moved ln k there by up to 3.0 at 2969 K, from its shape alone. For a
   pressure-dependent reaction, the parameters are the low-pressure limit k₀ with Ar as the collider and, for a
   fall-off reaction, the high-pressure limit k∞.
   Two more kinds of parameter set k at the pressure and the bath gas of a measurement:
   - **The collider ratios.** For each rate with k₀ and each collider X (N₂, H₂, O₂, H₂O): ln(k₀ of X / k₀ of Ar)
     at 1437 K, the middle of the anchors in 1/T. A change multiplies the k₀ of X by one factor at all T. Thus each
     mechanism keeps the temperature shape of its own ratio. Example: N₂/Ar of H + O₂ + M is 1.49 in Burke H2 and
     Glarborg 2018 and 1.61 in GRI-Mech 3.0.
   - **The fall-off shape.** F_cent of each Troe fall-off reaction at the three anchors.

   Thus a range of k is not conditional on fixed efficiencies or a fixed fall-off shape. There are 96 parameters:
   93 in Burke H2, 89 in Glarborg 2018, 90 in GRI-Mech 3.0. Step 7 finds the active parameters.

   The enthalpy of formation ΔfH(298.15 K) of each core species is the ATcT value (the live ATcT API, version
   1.228) in every mechanism. Thus a difference between mechanisms cannot come from ΔfH. The entropy and the heat
   capacity keep the values of each mechanism.
3. **Each mechanism keeps its own reactions.** We do not make one unified mechanism, and we do not add reactions to
   a mechanism. We identify a reaction by its reactants and products without the third body, thus the rate
   parameters of different mechanisms are the same quantities. The allowed range of a parameter is the same in
   each mechanism:
   - ln k and the collider ratios: from the lowest published value ÷ 2 to the highest published value × 2 (our
     rule).
   - F_cent: from the lowest published value − 0.2 to the highest + 0.2, inside 0.05 to 1 (our rule).
   - Where Nagy et al. (2015) evaluate k or k∞ (12 rates, 25 anchors inside their temperature range), the allowed
     range is the union of our rule and the Nagy range (the mean ln k of Nagy ± f(T) ln 10). Thus no anchor is
     narrower than the evaluated uncertainty, and every published value is inside. The Nagy range widens our rule
     at 13 of the 25 anchors.

   Our rule is not an evaluated uncertainty. The k₀ values of Nagy are for N₂, not for Ar, thus we do not use them.
   The report gives the Nagy range next to each verified and proven range. It also says if our range is inside the
   Nagy range, narrower than it, or outside it. Four published values are outside the Nagy range (step 4 check).
4. **One solve for each mechanism.** A set of rates fits in mechanism m when every simulated ignition delay of the
   group of m (step 8a) is inside the uncertainty of its measurement: |ln τ_sim − ln τ_meas| ≤ ln(1 + 2σ). The feasible set of m is all the sets of
   rates that fit in m. The range of each rate constant in m is its lowest and its highest value in this set. The
   surrogates cover the region near the data (step 8a). If a range end is at the edge of this region, the region
   becomes larger. Thus the region does not set a range.
5. **The overlap.** For each rate parameter, the answer is the part of its range that all mechanisms share: from the
   highest low end to the lowest high end. At a value in the overlap, each mechanism fits every measurement of its
   group, each with its own values of the other rates.
   - A mechanism without the reaction or without the parameter gives no limit to it. Example: Burke H2 has no
     H + HO₂ ⇌ H₂O + O. The report names the mechanisms that give each range.
   - A mechanism with an empty feasible set cannot fit the data with any rates in the allowed range. The report
     says so and gives the overlap of the other mechanisms.
   - If the highest low end is above the lowest high end, there is no common range. The report gives the gap in
     ln k and the two mechanisms that make it.

### When the data do not fit together

The step-8 test found that no point in the allowed box fits all 650 measurements, in any mechanism. We do not change
a measurement or its uncertainty. We report the data as they are (your decision, 2026-11-23).

- **The group of a mechanism.** Step 8a finds the point of the parameters where the most single measurements fit
  their published uncertainty. The measurements that fit at this point are the group of the mechanism. Each
  mechanism has its own group.
- **The ranges are for the group.** A range of a parameter is the set of values that fit every measurement of the
  group. The report gives the number of measurements in the group and their sources.
- **The measurements outside the group.** The report lists each of them with its miss in measurement uncertainties.
  Thus the reader sees which data the ranges do not use, and how far each of these data is from the model.

We use single measurements, not whole sources (your choice). In the linear model of step 7, 9 of the 16 sources do
not fit even alone. Their points conflict with other points of the same source. Thus the largest group of whole
sources has only 42 to 62 of the 650 measurements. The largest group of single measurements has 451 to 470 or more.

In all three mechanisms, the same measurements are outside the group: Chaumeix 2007 (17 of 17), most of Fujimoto
1967 and Asaba 1965, and about half of Wang 2003. This shows a problem in these data or in our simulation of them,
not in the chemistry of one mechanism.

The optimiser chooses the group, not a reason in a paper. Thus the list of measurements outside the group is part of
the result. If we find a reason for a conflict in a paper later, the report gives it next to the measurement.

We report two results for each mechanism:

- **Verified range.** We simulate each end directly, and it fits every measurement of the group. The true range
  contains it.
- **Proven range.** No value outside it fits the group. The proof uses the surrogates of step 8b with their
  measured error; it is as sure as that error bound.

### Checks against a fit for a wrong reason

The bounds keep each parameter plausible. But the parameters can absorb a model error, also inside the bounds.
Examples of a model error: a wrong signal definition, a missed reaction, or a pressure rise that is not in the
simulation.

A parameter that acts on only a part of the data can absorb an error in that part. Example: the N₂/Ar ratio can
absorb an error of 30 % in the 142 points in N₂, inside its bounds. The points in Ar do not change. Then all
points fit, and the error is not visible. Thus we do these checks:

1. **Step 5 first.** We do no solve before step 5 gives the delays with the ignition signal of each file. At its
   own point, each mechanism gives delays 1.14 to 15.9 × the measured delays (step 5 check, one point of each
   source). We use facility effects where the data give them, and we leave out the points where they are not known.
   A sentence of a paper is not data until we read it.
2. **What holds each end (step 9).** At each end of a range, we list the other parameters that are at an allowed end
   (within 1 % of the allowed width). Such an end comes from a bound, not only from the data.
3. **Each source (step 9).** For each of the 16 sources, we find if a point fits this source and all the other
   sources. We list a source that fits only when a parameter that acts mostly on it is far from the values of all
   mechanisms. We examine this source. We do not accept it without examination.
4. **Held-back points (step 11).** We solve once without the 142 points in N₂. Then we find if the N₂/Ar range
   from the points in Ar predicts the points in N₂. If it does, the ratio is a physical result. If the points in
   N₂ fit only when they are in the solve, the ratio probably absorbs an error. The report gives the two results.

## The data

The hydrogen files have 998 ignition delays, each with an uncertainty. We use the shock-tube points of 16
sources, from 0.23 to 87 atm and from 1000 to 2554 K: 650 of 786 points (step 1).

- The measurement uncertainty of a point is ln(1 + 2σ) in ln τ, with σ the relative standard deviation of its delay
  in its file: a delay fits within two standard deviations. The values of σ are from 0.10 to 0.47, thus the
  uncertainties are from 0.18 to 0.66 in ln τ (a factor of 1.2 to 1.94).
- We leave out 7 points of Zhang 2012. Their files give delays 10⁴ times longer than the next points, for example
  134.1343e+002 ms after 94.24753e-002 ms. Almost certainly the sign of the exponent is wrong. They stay out until
  we check the paper.

- The 212 points of rapid compression machines are not in the first solve. Their files give no volume history,
  and we do not invent one.
- 307 points use OH* as the ignition signal. We add one OH* sub-mechanism (Somers 2013) to every mechanism. Its
  reactions do not move. A check shows that it changes no ground-state delay.
- **Facility effects.** A shock tube is not an ideal vessel. Behind the reflected shock, the pressure increases
  slowly, and long delays become shorter. Step 1 reads the pressure rise of each file. Step 5 then makes the volume
  follow the isentropic compression for that rise, as PyTeCK does. No file gives a pressure rise. The papers
  that we could read give one value only, for Pang 2009, and only as a mean (data/facility_effects.csv).
- We leave out the 129 points below 1000 K, because their facility effects are not known. Olm et al. (2014) and
  Varga et al. (2015, 2016) left out these points for the same reason. They stay in left_out_points.csv. When we
  have the pressure rise of a source, its points come back.
- Data errors: the file of "Cohen 1986" gives a wrong reference; the data are Cohen and Larsen (1967). The DOI of
  Petersen 1996 is the paper on methane.

## The rules

1. We write one code at a time. We start the next code only after you accept the check of the last code.
2. Each code does one job. Each check uses numbers from a result file.
3. We start with three mechanisms (Burke H2, Glarborg 2018, GRI-Mech 3.0) and the 650 shock-tube points. We use
   the full pool only after the result is correct.

## The steps

| Step | Code | What it does | The check |
|---|---|---|---|
| 1 | `measurements.py` | Reads the data files: T, p, mixture, τ, the measurement uncertainty and the ignition signal. | The number of points of each source agrees with its file. A plot of τ against 1000/T for each source. |
| 2 | `core.py` | Cuts each mechanism to its measurement core. It joins the reactions of one collider (H + O₂ + Ar → HO₂ + Ar) to the key of their reaction. | `check_core.py`: the core gives the same delay as the full mechanism within 0.5 %. In the pool, 85 of 89 mechanisms pass; we examine the other 4. |
| 3 | `thermo.py` | Puts the ATcT ΔfH(298.15 K) of each core species into each core. It moves the enthalpy of each species by one constant (the a6 coefficient of NASA-7); S and Cp do not change. OH* moves with OH. | `check_thermo.py`: H(298.15 K) agrees with ATcT within 1 J/mol; S and Cp agree with the step-2 core. The change of the delay at the 16 check points of step 2, in bands. |
| 4 | `parameter_space.py` | Gives each parameter (ln k, collider ratio, F_cent) its key and its allowed range. Each mechanism becomes one point. It counts the parameters. A mechanism whose own k is zero (Glarborg: O + O with Ar) has no parameter for it. | `check_parameter_space.py`: the own anchor values agree with the mechanism; at a random point, k(T) goes through the point at the anchors; each own value is inside the allowed range. The collider ratios agree with the rates of progress of Cantera; F_cent agrees with the fall-off function of Cantera. Reported: the difference between the mechanisms at the same anchor values. |
| 5 | `simulate.py` | Simulates the delay of one measurement at one point of the parameters in one mechanism, with the ignition signal of its file and its pressure rise if the file gives one. Cantera changes A, n and Ea of each reaction of a rate. Each three-body reaction is split by collider, because Cantera does not apply a new efficiency; a collider ratio then changes the A of the reaction of its collider. The two Troe reactions are Python rates (falloff_rate.py), thus F_cent can change. A run also ends at 3 × the time of the signal peak when the signal is then 1 % lower and its rise is 0.2 of the rise at equilibrium (added at step 8; the delays do not change). The solver uses an absolute tolerance of 1e-20 on the mass fractions, because OH* peaks near 1e-15, the Cantera default. With the default, the OH* trace was noise, and a change of 4e-15 in the parameters moved one delay by 0.066 in ln τ (step 8a). | `check_simulate.py`: the rates agree with Cantera's own rates at the published point and with a model that the check changes by itself at a random point; the delays agree with PyTeCK and with smaller time steps; at its own point, each mechanism gives its own delay within 0.5 %. |
| 6 | `fit_test.py` | Simulates all measurements at one point and gives the miss of each in measurement uncertainties (2σ). | The published points: the misses agree with step 5. |
| 7 | `sensitivities.py` | Calculates S = d ln τ / d (parameter) for each measurement and each parameter at the published point (central differences). It finds the active parameters and the singular values of linear_change. It measures the time of one simulation. | `check_sensitivities.py`: each simulation gives a delay; forward and backward differences agree for 95 % of the entries above 0.1 (result: 99.5 % to 99.6 %). We know the cost of steps 8 and 9 before we run them. |
| 8a | `start_point.py` | Finds the group and a start point of each mechanism, one mechanism at a time. In each round, a mixed-integer linear program finds the step that fits the most measurements in the linear model, inside a trust region. Direct simulation then counts the measurements that fit. The first round uses S of step 7; the next rounds use new forward differences. Then the start point moves to the middle of the group if every measurement of the group still fits there. It also gives the region of step 8b: for each active parameter, its linear range in the group, made 1.5 × wider, inside the allowed box. | `check_start_point.py`: on a small known problem, the program finds the same group size as a search over all subsets. At each start point, every measurement of the group fits its published uncertainty in direct simulation, and every measurement that fits is in the group. Reported: the group by source and mechanism, the misses outside the group, and the gap of the solver. |
| 8b | `surrogate.py` | Samples all active parameters over the region of step 8a (Sobol; 20 % held back). The region has one of two shapes. The axis shape is one range for each parameter. The ridge shape is a box in the directions of the singular value decomposition of S at the start point: narrow across the ridge of the data, long along it, and cut to the allowed box. In this region, rejection of Sobol points works in few dimensions. In many dimensions almost every point falls outside the box (Burke, 73 parameters: 0 of 1 000 000), thus a hit-and-run random walk samples the region. The held-back samples come from an independent chain. The laptop test compares the two shapes. It simulates all delays at each sample. For each measurement, it fits one quadratic in the parameters that are active at that point (step-7 S × region width / u > 0.1). The number of samples is 3 × the number of quadratic terms of the point with the most active parameters. | `check_surrogate.py`: hit-and-run agrees with exact samples on a known region; on the held-back samples, the surrogate error is less than 0.1 of the measurement uncertainty at every point. This error includes the effect of the active parameters that the quadratic of a point does not use. At the start point of step 8a, the surrogate agrees with direct simulation within the same limit. |
| 9 | `verified_ranges.py` | For each active parameter, the lowest and the highest ln k with all surrogate misses of the group ≤ the measurement uncertainty (SLSQP, several starts). Then it simulates each end directly. It lists the other parameters at an allowed end, and it tests each source (the checks against a fit for a wrong reason, 2 and 3). It gives the misses outside the group at each end. | Each end fits every measurement of the group in direct simulation. An end that does not fit moves inward until it fits. An end at the edge of the region of step 8a makes the region larger. |
| 10 | `proven_ranges.py` | The outer bound: the same lowest and highest ln k with each measurement uncertainty of the group made wider by the surrogate error, solved as a convex (semidefinite) relaxation. | The verified range is inside the proven range. |
| 11 | `combine.py` | The overlap of the mechanisms. Each mechanism has its own group, thus the report gives the measurements that are in the groups of all the mechanisms. The solve without the points in N₂ (check 4). | Each end of the overlap is inside the range of every mechanism that has the parameter. |
| 12 | `report.py` | Writes one table and one figure for each reaction: the verified range, the proven range and the Nagy range. It lists the group of each mechanism by source, and each measurement outside a group with its miss. | Every number comes from a result file. |

In step 7, one parameter at a time moves over its full allowed range. Then linear_change is the change of the delay at one point, in
measurement uncertainties (2σ). It is a linear estimate from S at the published point.

A parameter is active when its largest linear_change is more than ACTIVE_LIMIT = 0.1 (your choice at step 7). A
parameter is active at a point when its linear_change at that point is more than 0.1. An inactive parameter stays at
its published value in steps 8 to 10. The
report gives its allowed range and says that these data do not fix it. The start point of step 8a fits every measurement
of the group, thus the feasible set of the group is not empty.

## What we leave out at the start

- the joint fit, the uncertainty scenarios and the laboratory offsets;
- the reactions outside the measurement core;
- the rapid-compression-machine points;
- the thermochemistry as parameters: ΔfH is from ATcT, S and Cp are from each mechanism.

## Later, when the first result is correct

1. Evaluated uncertainties for the rates that Nagy (2015) does not give, and above 2500 K.
2. The full pool of mechanisms.
3. The rapid-compression-machine points, when we have their volume histories.

## The cost

Each mechanism needs its own solve with 650 measurements. Step 7 measured the time of one simulation: the mean is
434 ms (Burke), 361 ms (Glarborg) and 282 ms (GRI). Two changes at step 8 make a simulation faster: a run ends
after the signal peak, and the largest time step is the delay / 500. But samples in the allowed box take
longer than the published point. The times below are for 8 processes, with ACTIVE_LIMIT = 0.1 (Burke / Glarborg /
GRI):

| Method | Simulations | Time |
|---|---|---|
| Sensitivities, 89 to 93 parameters (step 7, done) | 120 900 / 115 700 / 117 000 | 1.8 / 1.5 / 1.2 h |
| One quadratic in all 66 to 73 active parameters for each point (not used) | 5.4 / 5.3 / 4.4 × 10⁶ | 82 / 66 / 43 h |
| One quadratic in the active parameters of each point, 44 to 46 at most (step 8) | 2.2 / 2.1 / 2.0 × 10⁶ | about 70 h in total (step 8 test) |
| Direct simulation of the range ends, 10 runs for each end (step 9, estimate) | 0.95 / 0.94 / 0.86 × 10⁶ | 14 / 12 / 8 h |

Each step runs first as a short test on the laptop. The test uses the same code on a smaller problem: a larger
active limit (step 8: 5 measurement uncertainties) gives fewer active parameters. You accept each step from its
test. Then one Slurm job runs the full workflow on the cluster.
