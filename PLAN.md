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
   The design "The allowed range from direct and theory k" (2026-12-18) replaces the rule with a network of the
   direct and theory studies where they cover an anchor.
4. **One solve for each mechanism.** A set of rates fits in mechanism m when every simulated ignition delay of the
   group of m (step 8a) is inside the uncertainty of its measurement: |ln τ_sim − ln τ_meas| ≤ ln(1 + 2σ). The feasible set of m is all the sets of
   rates that fit in m. The range of each rate constant in m is its lowest and its highest value in this set.

   The surrogates cover the region near the data (step 8a). We use a surrogate only inside its region. If a range
   end is on a face of the region inside the allowed box, the region becomes larger in that direction. Then step
   8b samples the larger region again. If one quadratic then misses by more than 0.1 of the uncertainty, we cut the
   region into pieces with their own quadratics. Thus the region does not set a range. The section "How a
   surrogate is used" gives the rules for each surrogate.
5. **The overlap.** The overlap uses only ranges of the same group (your decision, 2026-11-26). The groups of
   step 8a are different: in the laptop test, 413, 420 and 420 measurements, and 387 in all three groups. A range
   of a smaller group is wider, because it has fewer conditions. Thus an overlap of ranges of different groups
   compares different questions. The hand-worked example showed this: Burke and Glarborg fit A, B and C, GRI fits
   only A and B, and the overlap of ln k was empty.

   Thus step 8c finds the shared group: the largest set of measurements that fits in every mechanism, each
   mechanism at its own point. Steps 9 and 10 give the range of each mechanism for the shared group. For each
   rate parameter, the answer is the part of these ranges that all mechanisms share. It goes from the highest low
   end to the lowest high end. At a value in the overlap, each mechanism fits every measurement of the shared group, each
   with its own values of the other rates.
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
- **The shared group.** Step 8c finds the largest set of measurements that fits in all mechanisms. The overlap of
  step 11 uses only the ranges of this group. The report also gives the range of each mechanism for its own group.

We use single measurements, not whole sources (your choice). In the linear model of step 7, 9 of the 16 sources do
not fit even alone. Their points conflict with other points of the same source. Thus the largest group of whole
sources has only 42 to 62 of the 650 measurements. The largest group of single measurements has 451 to 470 or more.

In all three mechanisms, the same measurements are outside the group: Chaumeix 2007 (17 of 17), most of Fujimoto
1967 and Asaba 1965, and about half of Wang 2003. This shows a problem in these data or in our simulation of them,
not in the chemistry of one mechanism.

The optimiser chooses the group, not a reason in a paper. Thus the list of measurements outside the group is part of
the result. If we find a reason for a conflict in a paper later, the report gives it next to the measurement.

We report two results for each mechanism and each group (its own group and the shared group):

- **Verified range.** We simulate each end directly, and it fits every measurement of the group. A point a little
  further out on the same line does not fit. The true range contains the verified range.
- **Proven range.** Inside the final region, no value outside it fits the group. This statement has one condition:
  at each point of the region, the surrogate error is not more than the held-back error. A second test shows that
  no point that fits with the wider uncertainties is on a face of the region inside the allowed box. Thus the
  points that fit and that connect to the start point stay inside the region.

The proven range has two limits. First, epsilon is the largest surrogate error at the held-back samples and at the
bounds. It is not a sure bound at every point, and the report gives this condition with each range. Second, the proof does not exclude a separate set of
points that fit at a different place in the allowed box. Step 10b searches for such a set, but it cannot
prove that there is none.

### How a surrogate is used (2026-12-14)

The steps use surrogates in four places. Each place has its own region and its own rules (the table at the end of
this section). This section gives one definition. Each step that uses a surrogate must obey it.

**The surrogate.** A surrogate q_i is a full quadratic of the miss of one measurement i, ln τ_sim − ln τ_meas, in
the active parameters. The parameters are scaled to w in [−1, 1] on the region of the surrogate. A quadratic in n
parameters has (n + 1)(n + 2)/2 terms. For the 17 active parameters of GRI-Mech 3.0, this is 171 terms.

**The rules.**

1. **Region.** Each surrogate has one region: a box or a piece. A step never calculates a surrogate outside its
   region.
2. **Samples.** Direct simulation gives the misses at random points of the region. The number of points is
   SAMPLES_PER_TERM (3) times the number of terms. The fit does not use one point in HELD_BACK_EVERY (5).
3. **Error.** epsilon_i is the largest error of q_i at the held-back points. Step 10 also simulates the point of
   each bound of the relaxation. If the error at this point is more than epsilon_i, epsilon_i becomes larger.
4. **Use.** A point of the region fits the surrogate problem when |q_i(w)| ≤ u_i + epsilon_i for each measurement
   of the group. B2BDC uses the same rule.
5. **Acceptance.** A surrogate is accepted when epsilon_i ≤ L × u_i. L = 0.3 is the SPLIT_LIMIT of step 9, and it
   is our choice. When a surrogate is not accepted, the step does one of these three things, and the report says
   which:
   - It cuts the piece into two halves, and it fits new surrogates in each half.
   - It removes the condition of measurement i from the relaxation of that piece. This is always safe for an outer
     bound. Fewer conditions permit more points, thus a bound cannot become too narrow. But it can become wider.
   - It keeps the condition. The condition is correct, but weak. It can still remove a piece where |q_i| is much
     more than u_i + epsilon_i at all points, for example a piece far from F.
6. **Role.** Surrogates give only outer bounds: the proven ranges (step 10) and the removal of boxes (gate tests).
   Direct simulation gives all the other results: the verified ends, the corner walk, the VCM check and the misses
   of the measurements outside the group.

**Why the acceptance rule is necessary.** Without a limit, rule 4 accepts a point for each value of epsilon_i. In
the first gate test, epsilon / u was 1.30 (median) and 37 (largest). A measurement with epsilon = 37 u permits
almost all points of the region. Then the proof is correct, but it removes almost nothing. Gate test 4 removed 1 of
21 slabs (4.1 × 10⁻⁶ of the allowed volume).

With rule 5, the report shows each piece and each measurement that is not accepted before the relaxation starts.

**The condition of the proof.** epsilon_i is the largest error at the held-back points. It is not a sure bound at
each point of the region. If the true error at a point is more than epsilon_i, the relaxation can remove a point
that fits (limitation 7 in `minimal/README.md`). The report gives this condition with each proven range. B2BDC has
the same condition.

**What rule 5 does not repair.** A test used the pieces of round 29 of gate test 3 without the measurements with a
large epsilon. These measurements limit F near the faces that fail. When the test removed them, fewer faces passed
(72, then 55 of 184 at 0.05 u). Thus the removal of a condition keeps a bound correct, but it does not make the
proof stronger. Only a smaller piece or a more accurate surrogate does this.

Also, with epsilon = 0 for all
measurements, only 37 of the 112 failed faces passed. Thus a part of the failure comes from the relaxation or from
F, not from the surrogates.

**Where the steps are different from this definition now.**

| Place | Region of a surrogate | Parameters in q_i | Rule on epsilon now |
|---|---|---|---|
| Standard steps 8b to 10 | The ridge region, in pieces | The parameters that are active at the point | A cut when epsilon > 0.3 u; the check needs < 0.1 u |
| Minimal step 10 (`minimal/proven_range.py`) | 1.5 × the verified ranges | All 17 | No limit |
| Gate tests 1 to 3 | The allowed box, then boxes that grow and are cut | All 17 | No limit; gate test 3 cuts a piece when a face fails |
| Gate test 4 | 21 slabs that fill the rest of the allowed box | All 17, for a set of 40 measurements in each slab | No limit; the removal of conditions (rule 5) is part of the design |

The change of minimal step 10 to rule 5 waits for your decision on the limitations of the minimal code. They are on
hold now.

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
4. Each step code has only its method. Code that more than one step uses is in the step that defines it:
   `minimal/fit_test.py` (the miss and the fit test), `minimal/sensitivities.py` (S at a point) and
   `standard/region.py` (the region of step 8b).
5. The checks are in the folder `checks`. Run a check from the folder k_ranges: `python -m checks.check_<step>`.
6. The folder `minimal` has steps 1 to 7 and the minimal code of steps 8, 9 and 10. It does not use code outside
   its folder. The step modules have the computation only. `minimal/main.py` has one driver for each step: it
   reads the files, calls the step module and writes the files. `minimal/run.py` runs the drivers of the job that a job file
   defines, for example `python -m minimal.run minimal/jobs/hydrogen.yaml`. `minimal/run_minimal.slurm` submits
   `run.py` with one job file to Slurm.
7. The folder `standard` has the full code of steps 8 to 10. It uses steps 1 to 7 of `minimal`. We test each
   addition there before it goes into `minimal`. Run a module of `standard` from the folder k_ranges:
   `python -m standard.<module>`.

## The steps

| Step | Code | What it does | The check |
|---|---|---|---|
| 1 | `minimal/measurements.py` | Reads the data files: T, p, mixture, τ, the measurement uncertainty and the ignition signal. | The number of points of each source agrees with its file. A plot of τ against 1000/T for each source. |
| 2 | `minimal/core.py` | Cuts each mechanism to its measurement core. It joins the reactions of one collider (H + O₂ + Ar → HO₂ + Ar) to the key of their reaction. | `checks/check_core.py`: the core gives the same delay as the full mechanism within 0.5 %. In the pool, 85 of 89 mechanisms pass; we examine the other 4. |
| 3 | `minimal/thermo.py` | Puts the ATcT ΔfH(298.15 K) of each core species into each core. It moves the enthalpy of each species by one constant (the a6 coefficient of NASA-7); S and Cp do not change. OH* moves with OH. | `checks/check_thermo.py`: H(298.15 K) agrees with ATcT within 1 J/mol; S and Cp agree with the step-2 core. The change of the delay at the 16 check points of step 2, in bands. |
| 4 | `minimal/parameter_space.py` | Gives each parameter (ln k, collider ratio, F_cent) its key and its allowed range. Each mechanism becomes one point. It counts the parameters. A mechanism whose own k is zero (Glarborg: O + O with Ar) has no parameter for it. | `checks/check_parameter_space.py`: the own anchor values agree with the mechanism; at a random point, k(T) goes through the point at the anchors; each own value is inside the allowed range. The collider ratios agree with the rates of progress of Cantera; F_cent agrees with the fall-off function of Cantera. Reported: the difference between the mechanisms at the same anchor values. |
| 5 | `minimal/simulate.py` | Simulates the delay of one measurement at one point of the parameters in one mechanism, with the ignition signal of its file and its pressure rise if the file gives one. Cantera changes A, n and Ea of each reaction of a rate. Each three-body reaction is split by collider, because Cantera does not apply a new efficiency; a collider ratio then changes the A of the reaction of its collider. The two Troe reactions are Python rates (falloff_rate.py), thus F_cent can change. A run also ends at 3 × the time of the signal peak when the signal is then 1 % lower and its rise is 0.2 of the rise at equilibrium (added at step 8; the delays do not change). The solver uses an absolute tolerance of 1e-20 on the mass fractions, because OH* peaks near 1e-15, the Cantera default. With the default, the OH* trace was noise, and a change of 4e-15 in the parameters moved one delay by 0.066 in ln τ (step 8a). | `checks/check_simulate.py`: the rates agree with Cantera's own rates at the published point and with a model that the check changes by itself at a random point; the delays agree with PyTeCK and with smaller time steps; at its own point, each mechanism gives its own delay within 0.5 %. |
| 6 | `minimal/fit_test.py` | Simulates all measurements at one point and gives the miss of each in measurement uncertainties (2σ). | The published points: the misses agree with step 5. |
| 7 | `minimal/sensitivities.py` | Calculates S = d ln τ / d (parameter) for each measurement and each parameter at the published point (central differences). It finds the active parameters and the singular values of linear_change. It measures the time of one simulation. | `checks/check_sensitivities.py`: each simulation gives a delay; forward and backward differences agree for 95 % of the entries above 0.1 (result: 99.5 % to 99.6 %). We know the cost of steps 8 and 9 before we run them. |
| 8a | `standard/start_point.py` | Finds the group and a start point of each mechanism, one mechanism at a time. In each round, a mixed-integer linear program finds the step that fits the most measurements in the linear model, inside a trust region. Among steps with the same number, it takes the step that brings the other measurements closest to their uncertainty. This second goal only guides the search, because near the explosion limit a linear step often misses in direct simulation. Direct simulation then checks each step. The search keeps a step when more measurements fit, or the same number with a smaller total excess. Then the start point moves to the middle of the group if every measurement of the group still fits there. This move can add measurements that are just outside their uncertainty at the last point of the search. In the laptop test, it added 1 measurement for Burke H2 and 2 for Glarborg 2018. The step also writes the ridge region of step 8b (`standard/region.py`). | `checks/check_start_point.py`: on a small known problem, the program finds the same group size as a search over all subsets. At each start point, every measurement of the group fits its published uncertainty in direct simulation, and every measurement that fits is in the group. Each kept round fits more measurements or has a smaller total excess. Reported: the group by source and mechanism, the misses outside the group, and the gap of the solver. |
| 8c | `standard/common_group.py` | Finds the shared group: the largest set of measurements that fits in all mechanisms, each mechanism at its own point. It runs the search of step 8a (`standard/start_point.py`) on all mechanisms together: one mixed-integer linear program has one flag for each measurement and one step for each mechanism. A measurement counts only when it fits in every mechanism. Step 8a is the same search with one mechanism. The search starts at the start points of step 8a, where the measurements in all three groups fit. The first round uses the sensitivities of step 8a at these points. Each program has a time limit of 900 s, not 300 s as in step 8a: the joint program is larger, and in a test the limit of 300 s left a gap of 17 %. Direct simulation checks each step in each mechanism, with the rules of step 8a to keep a step and to stop. Then the start point of each mechanism moves to the middle of the shared group if every measurement of the shared group still fits there. As in step 8a, this move can add measurements. Thus the shared group has at least as many measurements as the set in all three groups of step 8a. For each mechanism, the region of step 8b is the ridge region of the shared group, made larger where it must contain the start point of step 8a too. The files have the form of step 8a, thus steps 8b, 9 and 10 read them with `--region`. | `checks/check_common_group.py`: on a small known problem (two mechanisms, 10 measurements), the shared group has the size that a search over all subsets finds, and it is smaller than the group of each mechanism alone (result 2026-11-27: 5, 5; alone 6 and 9). A new simulation at each start point gives the saved misses. At the start points, every measurement of the shared group fits in every mechanism, and every measurement that fits in every mechanism is in the shared group. Each kept round fits more measurements or has a smaller total excess. The shared group has at least as many measurements as the set in all three groups of step 8a. Each region contains both start points of its mechanism. Reported: the shared group by source, and the measurements that are in a group of step 8a but not in the shared group. |
| 8b | `standard/surrogate.py` | Samples all active parameters over the ridge region of step 8a. The region is a box in the directions of the singular value decomposition of S at the start point: narrow across the ridge of the data, long along it, and cut to the allowed box. A hit-and-run random walk samples this region, because a simple rejection of random points does not work in many dimensions (Burke, 73 parameters: 0 of 1 000 000 points are inside). The held-back samples (20 %) come from an independent chain. It simulates all delays at each sample. For each measurement, it fits one quadratic in the parameters that are active at that point (step-7 S × region width / u > 0.1). The number of samples is 3 × the number of quadratic terms of the point with the most active parameters. | `checks/check_surrogate.py`: hit-and-run agrees with exact samples on a known region. On the held-back samples, the surrogate error is less than 0.1 of the measurement uncertainty at every measurement of the group. This error includes the effect of the active parameters that the quadratic of a point does not use. At the start point of step 8a, the surrogate agrees with direct simulation within the same limit. Reported: the errors outside the group. |
| 9 | `standard/verified_ranges.py` | For each active parameter and each group (own and shared), the lowest and the highest value with all surrogate misses of the group ≤ the measurement uncertainty (SLSQP, several starts). The surrogate only shows where an end is; direct simulation sets the end. The region is a union of pieces; each piece has its own samples and quadratics, and the search never uses a surrogate outside its piece. The first piece is the region of step 8a. The region loop: (1) a piece where the held-back error of a group measurement is more than SPLIT_LIMIT = 0.3 of its uncertainty is cut into two halves along its longest direction (at most MOST_PIECES = 32 pieces). This limit finds only large errors. With a limit of 0.1, Glarborg in the laptop test needed six halvings for one piece (0.19, 0.14, 0.14, 0.14, 0.12, 0.14, 0.08 u): the error comes from many directions together, and a cut halves only one direction. (2) The search finds each end in each piece. (3) If an end is on a face of its piece, and the far side of the face is inside the allowed box and not in another piece, a new piece is added next to the face. Its length is REGION_GROWTH = 0.5 × the width of the first region in that direction. The loop repeats (1) to (3), at most MOST_GROWTHS = 10 times; then the report says that the range is not complete. Then direct simulation sets each end on the line from an anchor (a point that fits in direct simulation) through the surrogate end. If the surrogate end does not fit, bisection finds the last point that fits between the two points. If it fits, the search first moves outward along the line until a point does not fit or the line reaches the allowed box. The bisection stops at END_TOLERANCE = 0.001 of the allowed width. The end is tight along its line only; thus the verified range is an inner bound. It lists the other parameters at an allowed end (check 2 against a fit for a wrong reason). It keeps the direct misses of all measurements at each end. Check 3 (each source) is not written yet. | `checks/check_verified_ranges.py`: on the hand-worked example (2 parameters, 3 measurements, 21 × 21 direct simulations on a grid), each range contains the value of every grid point where the group fits. On a line 0.01 beyond each end (401 direct simulations), no point fits the group: the end is not short. Each end fits every measurement of the group in direct simulation. The loop finishes. Result (2026-11-27, SPLIT_LIMIT 0.3 and bisection): all pass; GRI needs 10 pieces and 6 growths, and its high end of ln k₀(Ar) of H + O₂ + M is 35.852 (the grid point 35.779 fits). |
| 10 | `standard/proven_ranges.py` | In each piece of the final region, the uncertainty of each measurement of the group is made wider by epsilon. At first, epsilon is the largest held-back error of its quadratic in that piece. Then a convex relaxation finds the lowest and the highest value of each parameter with all quadratics inside the wider uncertainties. The relaxation puts a matrix W in place of w w^T, with the condition that [[1, w^T], [w, W]] is positive semidefinite (the Shor relaxation). It also keeps each product of two linear conditions of the piece. Its dual is the S-procedure of Bound-to-Bound Data Collaboration (B2BDC). cvxpy solves it with Clarabel, and with SCS when Clarabel fails. Each bound moves outward by 1e-6 of the allowed width for the solver tolerance. Then direct simulation at the point of the relaxation at each bound gives the surrogate error there. Where this error is more than epsilon, epsilon of that measurement in that piece becomes 1.2 times this error, and the bounds are found again (at most 5 rounds). The factor 1.2 is our choice; without it, the loop ends slowly. The reason: on the hand-worked example, the errors at the bounds were 0.8 to 4.7 times the held-back error. The proven range goes from the lowest to the highest bound of the pieces. For each face of the region inside the allowed box that no other piece covers, a second relaxation must show that no point on the face fits with the wider uncertainties. If faces of a piece fail, one larger piece replaces it: along each direction with a failed face, the piece becomes 1.5 times wider on the side of the failed face. The larger piece gets new samples and quadratics, and the rule of step 9 cuts it when its held-back error is more than 0.3 u. A larger piece can overlap other pieces. A part of a face that is inside another piece is inside the region, thus it needs no test. Then the step runs again. The reason: on the laptop test (GRI-Mech 3.0), 19 of 20 faces failed, because the region of step 8a is a little too small. On 11 faces, the smallest largest miss by the surrogate was 1.005 to 1.04 u. A new piece for each face needs 19 samplings of about 40 min each; one larger piece needs one. The region grows at most 10 times (--most-growths sets this number; 0 gives the bounds and the face tests of the region as it is). When faces still fail, the range is not proven. Then the step lists each failed face with the parameters that change most along its direction, and it marks each end that lies on a failed face. At such an end, the region stops the bound, not the data. | `checks/check_proven_ranges.py`: on the hand-worked example, each verified range is inside its proven range, the proven range contains every grid point where the group fits, each face passes and each solve is optimal. At each bound, the surrogate error at the point of the relaxation is not more than epsilon. On the laptop test, each verified range is inside its proven range. |
| 10b | `island_search.py` | Searches the allowed box outside the final region for a separate set of points that fit the group (an island). The proof of step 10 does not exclude such a set. The search starts at 20 points spread over the allowed box of the active parameters (a Sobol sequence), outside the final region. The number 20 is our choice. From each start, the search of step 8a runs with the measurements of the group only. A search that ends at a point outside the region where every measurement of the group fits in direct simulation has found an island. Then steps 9 and 10 run from this point, and the range of each parameter is the union of the ranges of the islands. If no search finds an island, the report gives the number of starts and the smallest largest miss of each search. This result is evidence, not a proof: an island between the starts can stay hidden. | `checks/check_island_search.py`: on the hand-worked example, the grid of 21 x 21 direct simulations shows each set of grid points that fit the group. The search finds a point in each set that has three or more grid points. Reported: for each mechanism, the starts, the end of each search and its largest miss. |
| 11 | `combine.py` | The overlap of the shared-group ranges of the mechanisms: from the highest low end to the lowest high end. It does not use the ranges of the own groups. The solve without the points in N₂ (check 4). | `checks/check_combine.py`: each end of the overlap is inside the shared-group range of every mechanism that has the parameter. Each range in an overlap has the same group. |
| 12 | `report.py` | Writes one table and one figure for each reaction: the verified range and the proven range for the own group and for the shared group, the overlap, and the Nagy range. It lists the group of each mechanism and the shared group by source, and each measurement outside a group with its miss. | Every number comes from a result file. |

In step 7, one parameter at a time moves over its full allowed range. Then linear_change is the change of the delay at one point, in
measurement uncertainties (2σ). It is a linear estimate from S at the published point.

A parameter is active when its largest linear_change is more than ACTIVE_LIMIT = 0.1 (your choice at step 7). A
parameter is active at a point when its linear_change at that point is more than 0.1. An inactive parameter stays at
its published value in steps 8 to 10. The
report gives its allowed range and says that these data do not fix it. The start point of step 8a fits every measurement
of the group, thus the feasible set of the group is not empty.

The minimal code of steps 8, 9 and 10 is the smallest code that does each step. It does not have the additions of
the full code (the folder `standard`). `minimal/README.md` gives the limitations of each step with evidence. For each
limitation, it gives the addition of the full code and its place in the minimal code. We put the additions into the
minimal code one at a time, and we record the result of each addition there.

### Steps 8 to 10 as one refine loop (proposed 2026-12-10)

**Why.** Steps 8, 9 and 10 of the minimal code each run one time, in a chain. Each step uses one assumption, and
no later step corrects it. The cluster run (job 12540682, ACTIVE_LIMIT = 3) and two checks on its results show
where each assumption fails (`checks/check_ends_and_faces.py`, `results/minimal/faces_check.csv` and
`results/minimal/ends_check.csv`):

| Step | Assumption | Result of the checks |
|---|---|---|
| 8, the walk | A local walk from one start point finds the ends of each range. | GRI-Mech 3.0: at 7 failed faces, a point 0.25 × the verified width past the verified end fits all 429 measurements. |
| 10, the region | F stays in the region (1.5 × the verified range). | One failed face stops all proven ranges of its mechanism. |
| 10, epsilon | The largest held-back error is a bound on the error at every point. | Glarborg 2018: at 11 face points, the quadratics fit with u + epsilon, but direct simulation misses by 1.01 to 1.38 u. |
| 10, the relaxation | One Shor relaxation over the full region is tight. | Burke H2: at all 32 face points, the quadratics miss by 1.02 to 1.22 × (u + epsilon). |

Check 5 shows that the walk ends are tight along two directions: the parameter axis and the walk direction. Only 14
of 588 points past an end fit, and each has a largest miss of 0.9995 u or more. Thus the walk misses the ends that
need many parameters to move together.

A correction of one step does not make the result robust. Thus steps 8.2, 9 and 10 become one loop. In the loop,
each failure gives the data for the next action.

**The state of the loop.**
- A list of boxes. Together, the boxes contain every point of F. At the start, there is one box: the allowed box of
  the active parameters.
- The fitting points (a technical name in this plan): the points where the group fits in direct simulation. At the start, there is one fitting
  point: the start point of step 8.1.
- For each box: its samples with their direct misses, one quadratic for each measurement of the group, and epsilon.

**One round of the loop.**
1. In each box, the Shor relaxation gives the outer bound at each end of each parameter, and its point w. When the
   relaxation of a box has no solution, the box contains no point of F. The loop removes this box.
2. Each box becomes the smallest box that contains its outer bounds (bound tightening). The samples inside the new
   box stay. New samples fill the box to 3 × T(n). Then the loop fits the quadratics and epsilon again.
3. Direct simulation of the group at the point of the relaxation at each end gives one of three results:
   - The group fits. The point is a new fitting point, and the inner bound moves to it.
   - The quadratics do not fit at the point. The relaxation is loose. The loop cuts the box into two halves along
     the parameter of the end.
   - The quadratics fit, but the group does not fit. The point becomes a sample of its box. The loop fits the
     quadratics and epsilon of the box again.
4. When a fitting point is outside all boxes, epsilon is not a bound. The loop stops, and the report gives the point.

**The inner bound.** The verified range of a parameter goes from its lowest to its highest value at the fitting
points. A search on the quadratics moves each fitting point outward. The quadratics give the slopes, thus the search
needs no simulation. Direct simulation then accepts the new point, or bisection finds the last point that fits, as
in step 9.

This search replaces the walk of step 8.2. On the cluster, the walk used 2.8 to 3.3 × 10⁶ simulations for
each mechanism, most of them for central slopes.

**The stop rule.** An end is closed when its outer bound minus its inner bound is at most GAP_TOLERANCE × the
verified width. We do not know GAP_TOLERANCE yet; the gate test gives data for it. The loop also stops at a budget
of simulations. The report gives each end with its gap and its state: closed, or open with the reason (the budget,
epsilon, or too many boxes).

**What stays an assumption.** Epsilon is the largest error at the samples, not a sure bound. Each simulated point of
the relaxation tests epsilon where an error has the largest effect. But a finite number of samples cannot make
epsilon a bound. The report says this.

The first box is the allowed box. Thus the two conditions of step 10 about
the region and about a separate part of F are not necessary.

**The risk: the cost.** In 17 to 21 dimensions, the number of boxes can increase quickly. One box needs 3 × T(n)
samples, and each sample simulates all measurements of the group. For 21 parameters and 434 measurements, this is
759 × 434 = about 330 000 simulations.

A quadratic in fewer parameters for each measurement helps less than we need. At the start point, we counted the
parameters that change a measurement by more than 0.3 u over the allowed width. The median count is 5. But it is
13 to 16 at 90 %, and 16 to 20 at most. Two things decrease the cost:
- A box far from F has misses much larger than u. Thus one coarse fit can remove it.
- The walk simulations of the cluster run are samples near F, and the loop can use them again.

**The gate test** (`checks/gate_bound_tightening.py`, GRI-Mech 3.0, 17 active parameters, 429 measurements). It does
steps 1 and 2 of the loop on one box, without cuts:
- Round 0: 513 samples for the fit (3 × T(17)) and 129 held-back samples, uniform in the allowed box. Then the
  quadratics, epsilon and the 34 outer bounds.
- Each next round: the box goes from the outer bounds of the last round. The samples inside the box stay, and new
  samples fill it. The test stops after 5 rounds, at 1 000 000 simulations, or when no width decreases by more
  than 5 %.
- The known fitting points: the start point, the 35 verified end points of step 9, and the 7 face points that fit.
  Each box must contain all of them.
- Reported for each round: the simulations, the failed simulations, epsilon / u (median, 90 % and largest), the
  box width / allowed width and the box width / verified width of each parameter, the known points outside the box,
  and the time.

The decision rule (written before the run):
- **The loop can start from the allowed box** when the widths do not decrease more within the budget, the median epsilon
  is at most 0.3 u, and every box contains all known fitting points. Then cuts close the rest of each gap.
- **The loop needs a different first box** when round 0 removes less than 25 % of the allowed width for most
  parameters. Then a quadratic on the allowed box is too coarse.
- **Epsilon is not a bound** when a box excludes a known fitting point. Then the loop needs a different error
  estimate before other work.
- The report gives all other results, and you decide.

**Result of the first gate test (2026-12-10).** The loop cannot start from the allowed box. Round 0 used 642 samples
× 429 measurements (100 minutes on 8 processes).
- Epsilon / u: median 1.30, 90 % 6.85, largest 37. The median error is larger than the measurement uncertainty.
- Round 0 removed nothing from 14 of the 17 parameters. Only H + O₂ ⇌ O + OH became narrower: 0.80, 0.15 and 0.98
  of the allowed width at its three anchors.
- The next box contained all 43 known fitting points.
- 15 simulations (on 10 samples) gave a delay of 0; the fit does not use them.
We stopped round 1, because its box was almost the same. You chose option 1: a first box near the fitting points
that grows (2026-12-10).

**Two tests on the step 10 data, before gate test 2.** They need no new samples. The face-point test called 53
failed faces "the relaxation is loose", because the quadratics do not fit at the point of the relaxation.
- With the RLT conditions (the products of the box limits) in addition, 3 of these 53 faces pass.
- A local search on the quadratics (SLSQP) from the point of the relaxation finds a point on the face where all
  quadratics fit for 43 of the 53 faces. Direct simulation at these points misses (median 1.14 to 1.24 u). But
  epsilon of these regions is small: the median epsilon / u is 0.000 to 0.001, and 90 % is 0.018 to 0.033.

Thus at the faces, the quadratics are wrong by about 0.2 u, much more than epsilon. The held-back samples are random
points of the box, and they do not test the faces and the corners, where the relaxation goes. This error makes a
bound wider, not wrong. But it shows that epsilon is not a bound at the extreme points. Thus item 3 of a round is the
main action of the loop. A point on a failed face becomes a sample, and the loop fits the quadratics again.

**Gate test 2** (`checks/gate_growing_box.py`, GRI-Mech 3.0). It does the loop with one box and no cuts:
- The first box is 1.5 × the smallest box that contains the 43 known fitting points, cut to the allowed box. The
  samples of the step 10 region and of the first gate test stay where they are inside the box.
- The relaxation has the RLT conditions. The known fitting points are not samples of the fit; they test epsilon.
- For each failed face, the local search finds the best point on the face, and direct simulation tests it. When the
  group fits, the box grows on that side by 0.5 × its width. When only the quadratics fit, the point becomes a
  sample. When the quadratics do not fit, the face stays failed, because this test has no cuts.
- The test stops when every face passes, after 12 rounds, at 900 000 simulations, or when the same faces fail in 3
  rounds with no growth.

The decision rule (written before the run):
- **Option 1 works** when every face passes within the budget, the outer bounds contain all fitting points, and no
  fitting point is outside u + epsilon of the quadratics.
- **Cuts are necessary** when the failed faces that remain are "the relaxation is loose", or when the same faces
  fail again after their points became samples. Then the next test adds cuts.
- **The box grows too much** when it reaches the allowed limit on most sides. Then the quadratics have the problem of
  the first gate test, and cuts are necessary from the start.

**Result of gate test 2 (2026-12-11).** Cuts are necessary. The test stopped after 3 rounds (112 812 simulations),
because the same 28 of 32 faces failed in each round. No face point fitted, thus the box did not grow.
- In each round, 25 or 26 failed faces were "only the quadratics fit", and 2 or 3 were "the relaxation is loose".
  The points of the first group became samples. The error of the quadratics at the new face points became smaller
  (median 0.097, 0.042 and 0.033 u), but the same faces failed again.
- All 43 known fitting points fit again in direct simulation (8 of them within the noise, largest miss 1.000045 u).
  No quadratic excluded a known fitting point.
- Epsilon / u: median 0.0006, 90 % 0.035, largest 0.73. Only 16 of 429 measurements have epsilon above 0.1 u.

The cause is a small set of measurements near the second explosion limit. At the face points, the measurement with
the largest miss has a median epsilon of 0.23 u. Seven measurements are the largest miss at the face points: Herzler
2009 and Naumann 2011 (OH* peak, 1002 to 1069 K, about 4 atm) and Slack 1977 (OH, 1004 and 1024 K, 2 atm). Their
wide bands u + epsilon let the relaxation reach the faces. The quadratics of the other 422 measurements are good.

**Two tests on the samples of gate test 2.** They need no new samples. Only the face points need simulation.
1. Epsilon only from held-back points where the measurement fits. Then 9 faces pass. But the quadratics then
   exclude 26 of the 43 known fitting points (by up to 0.0075 u). Thus this epsilon is not valid, and we do not use
   it. Epsilon from held-back points with a miss of at most 1.5 u excludes no known point, but only 5 faces pass.
2. The local search for a point on a face used u + epsilon. Thus it found points that use the wide bands, and these
   points did not fit. In test 1, the search had smaller bands, and 5 of its face points fit in direct simulation.
   These faces are on parameter rows 6 (high), 13 (low), 27 (low) and 37 (low and high). Thus F reaches these faces, and the box must
   grow there. The search for a fitting point must use u, not u + epsilon. The relaxation test still uses
   u + epsilon.

**Gate test 3** (`checks/gate_cut_boxes.py`, GRI-Mech 3.0, on the cluster with
`checks/gate_cut_boxes_mpi.slurm`). It does the loop with a box that grows and with cuts:
- The outer box starts as in gate test 2. It is a union of pieces. Each piece has its own samples, quadratics and
  epsilon. At the start, the outer box is one piece.
- A face of a piece is open when it is on a face of the outer box inside the allowed box. The relaxation of the
  piece with u + epsilon tests each open face. When the relaxation has no solution, the face of the piece passes.
  The halves of a cut piece keep the faces that passed.
- For each face that fails, the local search finds the point of the face with the smallest largest |q_i| / u_i.
  The search uses u. Direct simulation of the group at the point gives one of two results:
  - The group fits. The outer box grows on that side by 0.5 × its width. The grown outer box becomes one piece,
    and the earlier pieces end. Only the new part gets new samples: as many as a uniform fill of the grown box puts
    there.
  - The group does not fit. The point becomes a sample, and the piece is cut into two halves. The cut goes along
    the parameter with the largest effect on the quadratic of the measurement with the largest miss at the point.
- A piece gets new samples (to 642, as in gate test 2) only when it has an open face. The samples of the earlier
  tests stay.
- The first design made a new piece for each grown side. One laptop round showed that this costs too much: 13
  sides grew, and each new piece needed 642 samples (about 3.7 × 10⁶ simulations in the next round). One grown
  piece needs about 640 samples (275 000 simulations).
- The test stops when no open face is left, after 30 rounds, at 6 000 000 simulations, or at more than 64 pieces.
  When no open face is left, the relaxation of each piece gives the outer bound of each parameter.

The cost: a cut makes two halves, and each half needs about 321 new samples. Thus one cut costs up to 275 000
simulations. On 59 processes, this is about 20 minutes (about 250 simulations each second in the cluster run of
steps 8 to 10). On the laptop, it is about 45 minutes.

The decision rule (written before the run):
- **The loop works** when no open face is left within the budget, the outer bounds contain all fitting points, and
  no quadratic excludes a fitting point. Then the gap between the outer bound and the fitting points at each end
  gives data for GAP_TOLERANCE.
- **Cuts do not help** when the faces still fail after 3 cuts of the same region, and epsilon of the measurement
  with the largest miss at the face points does not decrease. Then the measurements near the second explosion limit
  need a different method.
- **Epsilon is not a bound** when a quadratic excludes a fitting point by more than the simulation noise.
- **The cost is too large** when the test stops at the budget or at 64 pieces with open faces. The report gives the
  open faces and their pieces.

**One laptop round of gate test 3 (2026-12-11).** This round used the box of gate test 2 and its samples
(30 459 simulations, `results/minimal/gate_cut_boxes_laptop_round0/`):
- 4 of 32 faces passed. 28 faces failed.
- At 13 of the 28 face points, the group fits in direct simulation (largest miss 0.987 to 0.999 u). Thus F reaches
  13 faces of the box: 1.5 × the span of the 43 known fitting points. The walk of step 8 missed these points.
- At 15 face points, the group does not fit (largest miss 1.002 to 1.245 u). At 13 of them, the measurement with the
  largest miss is one of the seven measurements near the second explosion limit.
- No quadratic excluded a fitting point.

**Result of gate test 3 (2026-12-11, cluster job 12603030).** The test stopped after 30 rounds with open faces. Thus
it gave no outer bounds. It used 2 716 857 simulations in about 2.9 hours (`results/minimal/gate_cut_boxes/`).
- In no round did a quadratic exclude a point where the group fits. Thus the test did not show that epsilon is not a
  bound.
- At 37 of 1 322 face points, the group fits in direct simulation. With the 43 known points, 80 points fit. On 9 of
  17 parameters, these points span at least 2 times the verified range of step 9:

| Parameter row | Reaction | Verified range of step 9 / allowed range | Span of the 80 points / allowed range |
|---|---|---|---|
| 1 | H + H2O2 <=> H2 + HO2 | 0.12 | 0.28 |
| 6 | H + HO2 <=> H2 + O2 | 0.12 | 0.71 |
| 12 | H + HO2 <=> OH + OH | 0.13 | 0.81 |
| 13 | H + HO2 <=> OH + OH | 0.10 | 0.34 |
| 27 | H + O2 (+ Ar) <=> HO2 | 0.10 | 0.39 |
| 34 | H + O2 (+ O2) <=> HO2, ratio to Ar | 0.10 | 0.31 |
| 37 | H + O2 <=> O + OH | 0.09 | 0.21 |
| 38 | H2 + O <=> H + OH | 0.07 | 0.21 |
| 67 | H2O2 (+ Ar) <=> OH + OH | 0.07 | 0.25 |

- On rows 6 and 12, the outer box reached the allowed limit on the two sides.
- At 1 285 face points, the group does not fit. The largest miss is near u: median 1.04 u, and 90 % are below
  1.17 u. At 1 263 of these points, the largest miss is less than u + epsilon of that measurement. Thus F is very
  near these faces, and the relaxation with u + epsilon cannot exclude them.
- At 1 034 of these points, the measurement with the largest miss is one of 8 OH* peak delays of Herzler 2009 and
  Naumann 2011. Four are at 1002 to 1060 K and 4 bar, near the second explosion limit. Four are at 1052 to 1178 K
  and 15 to 18 bar.
- Cuts make epsilon smaller, but slowly. After the last growth (round 25), 3 levels of cuts made 8 pieces of 1/8 of
  the volume. The median epsilon of the measurement with the largest miss went from 0.84 u to 0.32 u. The miss at
  the face points is only about 0.05 u more than u.
- The design has a fault. Each growth makes the outer box one piece again, and the cuts stop. From round 10 to
  round 25, the loop did the same 3 rounds again: a growth, two levels of cuts, and one face point that fits.
- The solver gave "optimal_inaccurate" in 605 of 1 322 face tests. The test counts these faces as failed. Thus the
  solver does not make a bound too wide, but some faces can fail only because of the solver.

Under the decision rule, "the loop works" and "epsilon is not a bound" do not apply. The outcome "cuts do not help"
applies in part: the faces still fail after more than 3 cuts, but epsilon decreases. The test stopped at the limit of 30 rounds,
not at the budget or at 64 pieces.

**A test without the measurements with a large epsilon** (`checks/gate_faces_without_measurements.py`, no new
simulations). It used the 8 pieces of round 29 with their quadratics. In each piece, the relaxation left out each
measurement with epsilon / u above a threshold. Then it tested the 184 faces of the pieces on the open faces of the
outer box:

| epsilon / u above | Measurements left out in a piece (median, largest) | Faces that pass |
|---|---|---|
| none left out | 0, 0 | 72 |
| 0.5 | 3.5, 13 | 71 |
| 0.2 | 16.5, 35 | 69 |
| 0.1 | 39.5, 53 | 66 |
| 0.05 | 65, 88 | 55 |

- With all measurements, none of the 108 faces that failed in round 29 passes. Thus the test gives the result of the
  run.
- Fewer measurements cannot make more faces pass. A point that the relaxation with all measurements allows is also
  allowed when some measurements are left out. The test agrees with this.
- Thus the measurements with a large epsilon are not the cause of the failed faces. They are the measurements that
  limit F near these faces, and the proof needs them. Their quadratics must be better near the faces.
- In at least one piece, 42 measurements have epsilon above 0.2 u. 31 of them are at 1000 to 1060 K and 2 to 5 bar,
  near the second explosion limit. Ten others are from Naumann 2011 (1006 to 1223 K, 4 to 18 bar). One is
  from Petersen 1996 (1344 K, 65 bar).

**A test with a smaller epsilon** (`checks/gate_faces_with_smaller_epsilon.py`, no new simulations). It used the
112 faces of the 8 pieces of round 29 that fail with all measurements and the full epsilon. More samples make
epsilon smaller, but they do not change u. Thus a face that fails with epsilon = 0 for all measurements cannot pass
when only epsilon becomes smaller.

| Change of epsilon | Measurements changed (median) | Faces that pass (of 112) |
|---|---|---|
| 0 for the measurements with epsilon / u above 0.5 | 2 | 2 |
| 0 above 0.2 | 13 | 12 |
| 0 above 0.1 | 37 | 21 |
| 0 above 0.05 | 66 | 29 |
| 0 for all measurements | 429 | 37 |
| 0.5 × epsilon | 429 | 19 |
| 0.25 × epsilon | 429 | 25 |
| 0.1 × epsilon | 429 | 30 |

- 75 of the 112 faces fail also with epsilon = 0 for all measurements. Thus a smaller epsilon can make at most 37
  faces pass. Samples only for the measurements with epsilon above 0.2 u can make at most 12 faces pass.
- For 21 of these 75 faces, the local search of round 29 found a point of the face where all quadratics are inside
  u. There, the quadratics have an error, because direct simulation gives a miss above u. More samples can make the
  quadratics better, but this test cannot show if that is sufficient.
- For 52 of these 75 faces, the quadratics are above u on all of the face, but only by a small value: the local
  search gives a median of 1.002 u. The relaxation is not sufficiently tight to show this small difference.
- The faces that pass with epsilon = 0 are farther from F: the local search gives a median of 1.056 u.

Thus the faces of the outer box are too near F. A face this near F needs quadratics and a relaxation with errors
smaller than the distance from the face to F.

**The fix of the growth (after the run).** A growth does not make the outer box one piece now. The pieces and their
cuts stay. Each piece that touches a grown side grows with it to the new face. This piece loses its quadratics and
the faces that it passed, and its new part gets new samples. The other pieces keep their quadratics and their passed
faces.

A test with fake simulations did 2 rounds with growths (rounds 2 and 3). After them, the 16 pieces fill the outer
box with no gap and no overlap: each of 200 000 random points is in one piece. But the cost increases quickly:
- The pieces asked for 541, 1 219, 4 688 and 10 084 new samples in rounds 1 to 4.
- The cause is that each piece needs its own samples.
- With the fault, each growth made one piece again, thus the cost stayed small.

**The margin rule (2026-12-12, two laptop rounds).** When the group does not fit at a face point, but the largest
miss is at most 1.1 u, the face is near F. Then the point becomes a sample, and the outer box grows on that side.
There is no cut. The outer bound stays a proof, but it can be wider than F. The test started
from the samples of the cluster run and from its 80 points where the group fits
(`results/minimal/gate_cut_boxes_margin/`).
- At all 80 points, the group fits again in direct simulation (at 8 of them within the noise).
- Round 0 used one piece with the samples of the cluster run and no new samples. 2 of 25 faces passed. At 17 face
  points, the largest miss was 1.007 to 1.090 u, thus the box grew on 17 sides. At 6 face points, it was 1.13 to
  1.21 u, thus the piece was cut.
- Round 1 used 1 282 new samples (550 000 simulations, 82 minutes). 14 of 48 faces of the 2 pieces passed.
- Of the 17 sides that grew, 7 passed in round 1 on the two pieces: rows 26 (low), 35 (low), 36 (low and high),
  37 (low) and 38 (low and high).
- The other 10 sides failed again, although the face points are now farther from F. At the 23 face points that do
  not fit, the largest miss is 1.11 to 1.85 u (median 1.29 u).
- The pieces became larger, thus epsilon increased: the largest epsilon / u went from 1.64 to 3.17.
- At 29 of the 34 failed faces of round 1, the measurement with the largest miss is one of 6 OH* peak delays. They
  are near the second explosion limit (Herzler 2009 and Naumann 2011, 1002 to 1069 K, 3.6 to 4.2 bar).
- After round 1, the box has 0.96 to 1.00 of the allowed width on rows 6, 12, 13 and 27.

Thus the margin rule moves faces to where a proof is possible, but the growth makes epsilon larger.

**The test with a smaller epsilon on round 1 of the margin rule** (`checks/gate_faces_with_smaller_epsilon.py
"GRI-Mech 3.0" gate_cut_boxes_margin 1`, no new simulations). The test made the 2 pieces again as round 1 fitted them.
It found the same 34 failed faces as the run.

| Change of epsilon | Measurements changed | Faces that pass (of 34) |
|---|---|---|
| 0 for the 10 measurements that are the largest miss at a face point of round 1 | 10 | 12 |
| 0 above 0.2 | 66 (median) | 20 |
| 0 for all measurements | 429 | 21 |
| 0.25 × epsilon | 429 | 14 |
| 0.1 × epsilon | 429 | 20 |

- 21 of 34 faces can pass with a smaller epsilon. In the cluster run, this was 37 of 112. Thus the margin rule moved
  the faces to where a smaller epsilon can help.
- 12 faces pass when only the 10 measurements have epsilon = 0. Eight of the 10 are OH* peak delays of Herzler 2009
  and Naumann 2011. The other two are Wang 2003 (OH, 1210 K, 4 bar) and Petersen 1996 (OH, 1314 K, 65 bar).
- 13 faces fail also with epsilon = 0. They are on rows 6 (low), 25 (high), 31 (low and high), 34 (high),
  35 (high) and 67 (low). Six of these 7 sides did not grow in round 0, because their face points missed by more
  than 1.1 u. Thus these faces are still near F: the largest miss at their face points is 1.04 to 1.31 u.
- Epsilon = 0 is the limit. Real samples give an epsilon above 0, thus these numbers are the most faces that can
  pass.

**The cheap cuts (2026-12-12, laptop).** A cut keeps the quadratics of the piece now. Each half keeps them in its
own coordinates, with the same epsilon. Only the measurements with epsilon above 0.2 u in the piece get new
quadratics in a half. Their new samples simulate only these measurements. For each of these measurements, the half
keeps the quadratic with the smaller epsilon.

A piece that a growth stretches makes no cut in that round, because the stretch removes the quadratics that the
halves keep.

With the margin rule, no cut occurred (`results/minimal/gate_cut_boxes_cheap/`, from the end of the margin run):
- In rounds 0 and 1, 1 and 2 face points were near F. Each round grew the box, and all 4 cuts waited.
- Round 0 again, with the samples of round 1 in the fits, gave 6 near face points on 6 sides. These sides stretched
  all 4 pieces, thus all 4 cuts waited again.
- Thus the margin rule grows the box in almost each round, and the cheap cuts do not occur.

Without the margin rule (MARGIN = 1, `results/minimal/gate_cut_boxes_cheap_no_margin/`, 3 rounds from the same
start), the box did not grow. The group does not fit at any of the 232 face points.

| Round | Pieces tested | Simulations for samples | Faces passed | Faces failed | Cuts | Measurements refit (better) | epsilon / u, 90 % | epsilon / u, largest |
|---|---|---|---|---|---|---|---|---|
| 0 | 4 | 0 | 40 | 48 | 4 | 0 | 0.59 | 4.46 |
| 1 | 8 | 0 | 14 | 79 | 8 | 742 (612) | 0.38 | 2.26 |
| 2 | 16 | 284 832 | 51 | 105 | 13 | 1 168 (716) | 0.30 | 2.26 |

- In round 1, each half had sufficient samples from the earlier runs. Thus the refit needed no new simulation.
- In round 2, the 16 halves got 3 923 new samples with 73 measurements each (mean). Full samples need 1 682 967
  simulations. Thus the cheap cuts cost 17 % of a full fill. The round took 67 minutes.
- At the face points, the largest miss is 1.09 to 1.11 u (10th percentile) and 1.25 to 1.28 u (median).
- The local search on the quadratics gives a median of 1.12 to 1.14 u. Thus the quadratics alone keep the faces out
  of F. The faces fail because epsilon is too large.
- At the measurement with the largest miss, the median epsilon / u went from 1.57 to 0.69 to 0.54 in rounds 0 to 2.
- The quadratics exclude none of the 80 points where the group fits. The 29 pieces fill the outer box with no gap and no overlap: each of
  200 000 random points is in one piece.

Thus the cheap cuts make epsilon smaller at 17 % of the cost of a full fill. But the number of failed faces
increases faster than the number of passed faces, because each half has its own faces. At this rate, MOST_PIECES =
64 stops the test in about 2 rounds.

The test found 2 faults in the code, and we fixed them. The round summary read the quadratics after a growth removed
them. A new start of a run filled the new parts again, although their samples were in the saved file.

**A new piece for each grown side (2026-12-12, three laptop rounds).** A growth does not stretch a piece now. The new
part of the outer box on each grown side is a new piece. When more than one side grows, the sides grow one after the
other. The new piece of a side covers the outer box after the sides before it. Thus the old pieces keep their boxes,
their quadratics and their passed faces, and a piece cuts also in a round with a growth.

The test started from the end
of the margin run, with the margin rule (`results/minimal/gate_cut_boxes_new_part/`).

| Round | Pieces tested | Full samples | Cheap samples (simulations) | Faces passed | Faces failed | Near | Cuts | New pieces | epsilon / u, 90 % | epsilon / u, largest |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 4 | 0 | 0 | 40 | 48 | 7 | 4 | 5 | 0.60 | 4.37 |
| 1 | 13 | 1 927 | 0 | 60 | 101 | 3 | 13 | 2 | 0.54 | 6.01 |
| 2 | 28 | 780 | 3 827 (366 011) | 67 | 125 | 0 | 24 | 0 | 0.41 | 6.64 |

- Growth and cuts occur in the same round now. After round 1, no side grew. The box has the full allowed width on
  rows 6, 12, 13 and 27.
- The new pieces are large, thus their epsilon is large. At the measurement with the largest miss, the median
  epsilon / u is 2.06 (round 1) and 2.33 (round 2) on the new pieces.
- The faces are far from F now. In round 2, the median largest miss at a face point is 1.57 u (halves) and 1.76 u
  (new pieces). The local search on the quadratics gives 1.24 u and 1.22 u. Thus the quadratics keep the faces out of
  F, but epsilon is too large for a proof.
- In round 2, the measurement with the largest miss is one of 6 OH* peak delays at 92 of the 125 failed faces.
  Five are near the second explosion limit (Herzler 2009 and Naumann 2011, 1002 to 1069 K, 3.9 to 4.2 bar). One is
  Naumann 2011 at 1178 K and 17.6 bar.
- The cheap samples of round 2 cost 22 % of full samples (366 011 of 1 641 783 simulations).
- The quadratics exclude none of the 80 points where the group fits. The 52 pieces fill the outer box with no gap and
  no overlap: each of 200 000 random points is in one piece.
- The 3 rounds used 1 679 180 simulations. The laptop slept for part of round 1, thus the wall time is not a measure
  of the cost.

Thus a new piece for each grown side solves the conflict between the growth and the cuts. But the proof does not
close: the number of failed faces increases in each round. The test below shows that the cause is epsilon of many
measurements, not only of the 6 OH* peak delays. The distance from the faces to F is not the cause.

**The test with a smaller epsilon on round 2 of the new-piece run** (`checks/gate_replay_smaller_epsilon.py`, no new
simulations). In this run, a half keeps the quadratics of its piece. Thus a new fit from the samples does not give
the quadratics of the run. This test replays the run: each simulation gets the saved misses of the run in the same
order. The replay made each point of the run with no change, and it found the same 274 failed faces in rounds 0 to 2.
Then the test solved the relaxation of each of the 125 failed faces of round 2 again with a smaller epsilon.

| Change of epsilon | Measurements changed (median) | Faces that pass (of 125) |
|---|---|---|
| 0 for the 6 OH* peak delays | 6 | 27 |
| 0 for the 19 measurements that are the largest miss at a face point of round 2 | 19 | 70 |
| 0 above 0.5 | 46 | 71 |
| 0 above 0.2 | 80 | 98 |
| 0 above 0.1 | 124 | 114 |
| 0 for all measurements | 429 | 120 |
| 0.5 × epsilon | 429 | 44 |
| 0.25 × epsilon | 429 | 76 |
| 0.1 × epsilon | 429 | 103 |

- 120 of the 125 faces pass with epsilon = 0. In round 29 of the cluster run, this was 37 of 112. Thus the faces are
  now sufficiently far from F, and a smaller epsilon can close almost all of them.
- The 6 OH* peak delays alone make only 27 faces pass. At the 92 faces where one of them is the largest miss, 20
  faces pass. Thus the other measurements also block these faces.
- Epsilon must become much smaller. Half of epsilon makes 44 faces pass, and one tenth of epsilon makes 103 faces
  pass.
- 5 faces fail also with epsilon = 0. Four are on piece 44 (rows 32, 33, 34 and 67), and one is on the new piece 46
  (row 32). At these faces, the local search gives 1.11 to 1.31 u.
- Of the 20 failed faces of the 2 new pieces, 19 pass with epsilon = 0, but only 1 passes when only the 6 OH* peak
  delays have epsilon = 0.
- Epsilon = 0 is the limit. Real samples give an epsilon above 0, thus these numbers are the most faces that can pass.

**The offline test of cubic terms** (`checks/gate_cubic_epsilon.py`, no new simulations). The test used the 28 pieces
of round 2 and the samples that the round used. For each piece, it fitted the quadratic of each measurement with a
miss at 642 samples or more.

The test then added cubic terms for each measurement with epsilon / u above 0.2: 2124
pairs of a piece and a measurement, with 130 different measurements. All shapes used the same samples (median 524)
and the same held-back samples. A full cubic has 1140 terms, more than the samples, thus the test did not fit it.

| Shape | Terms | Epsilon / u (median) | Epsilon / u (largest) | New epsilon / epsilon of the quadratic (median) | Pairs with half the epsilon or less |
|---|---|---|---|---|---|
| Quadratic | 171 | 0.52 | 6.64 | 1.00 | 0 % |
| Quadratic and w_j^3 | 188 | 0.50 | 6.44 | 0.96 | 0.1 % |
| Quadratic and cubic terms in the top 4 parameters | 191 | 0.40 | 5.60 | 0.78 | 12 % |
| Quadratic and cubic terms in the top 6 parameters | 227 | 0.37 | 6.19 | 0.69 | 22 % |
| Quadratic and cubic terms in the top 8 parameters | 291 | 0.36 | 5.85 | 0.65 | 27 % |

- No pair has one tenth of the epsilon of the quadratic or less. The test with a smaller epsilon showed that epsilon
  must become about 10 times smaller.
- For the 6 OH* peak delays, the result is almost the same: the median ratio is 0.68 to 0.96.
- The largest epsilon stays above 5.6 u with all shapes.

Thus cubic terms make epsilon smaller by about one third, but not by a factor of 10. A polynomial of a higher degree
in all of the piece does not close the proof at this cost.

**The offline test of a minimax fit** (`checks/gate_minimax_epsilon.py`, no new simulations). The proof uses the
largest error, but the least-squares fit makes the mean square error small. In round 2, the largest held-back error
is a median of 4.7 times the root-mean-square error. A minimax fit makes the largest error at the fit samples as small
as possible. The quadratic keeps its form, thus the face test does not change. The test used the same 2124 pairs and
the same samples as the test of cubic terms.

| Fit of the quadratic | Largest error at the fit samples / u (median) | Epsilon / u (median) | Epsilon / u (largest) |
|---|---|---|---|
| Least squares | 0.41 | 0.52 | 6.64 |
| Minimax | 0.13 | 0.55 | 6.80 |

- The minimax fit makes epsilon smaller for only 46 % of the pairs. The median ratio to least squares is 1.02.
- At the fit samples, the minimax error is 0.13 u, but at the held-back samples it is 0.55 u. Thus the quadratic
  does not follow the miss between the samples. A different fit of the same quadratic cannot change this.
- Pieces with more samples have a smaller epsilon: a median of 0.42 u with 609 to 2338 samples, and 0.57 u with 520
  samples or fewer. This is not a factor of 10.

Thus neither cubic terms nor a minimax fit makes epsilon 10 times smaller. With one quadratic for all of the allowed
box, the first gate test had epsilon / u of 1.30 (median) and 37 (largest). A smaller piece gives a smaller epsilon. Of the
methods that we tested, only a smaller piece makes epsilon much smaller.

**The change of epsilon in one cut** (`checks/gate_epsilon_per_cut.py`, no new simulations). The test replays the
new-piece run. The replay made each point of the run again with no change, and it found the same 274 failed faces.

In rounds 1 and 2, cuts made 34 halves. Each measurement with epsilon / u above 0.2 in the piece got a new quadratic
in each half: 2904 pairs of a half and a measurement. The ratio is epsilon of the new quadratic over epsilon of the
piece.

| Pairs | Number | Ratio (10th percentile) | Ratio (median) | Ratio (90th percentile) | Geometric mean of the ratio | Ratio of 0.5 or less |
|---|---|---|---|---|---|---|
| Round 1 | 744 | 0.29 | 0.70 | 1.13 | 0.63 | 27 % |
| Round 2 | 2160 | 0.37 | 0.84 | 1.41 | 0.77 | 19 % |
| Cut along the parameter with the largest change of the measurement | 1628 | 0.28 | 0.69 | 1.24 | 0.64 | 30 % |
| Cut along a different parameter | 1276 | 0.49 | 0.91 | 1.42 | 0.87 | 11 % |
| Epsilon / u above 1 in the piece | 644 | 0.28 | 0.69 | 1.18 | 0.62 | 31 % |
| All | 2904 | | 0.80 | | 0.73 | 21 % |

- A cut makes epsilon smaller for 71 % of the pairs. The geometric mean of the ratio is 0.73 for each cut.
- At this ratio, epsilon becomes 10 times smaller after 7.4 cuts in a row. When each cut goes along the parameter
  with the largest change of the measurement, 5.2 cuts are sufficient.
- The cut of the run goes along the parameter with the largest change of the measurement for 56 % of the pairs. A
  cut can follow only one parameter, but a piece has many measurements with a large epsilon.
- The ratio was 0.63 in round 1 and 0.77 in round 2. Thus the gain of a cut can become smaller in smaller pieces.

**The offline test of a cut rule with epsilon weights** (`checks/gate_cut_rule_test.py`, no new simulations). In the
new rule (`cut_votes_by_epsilon` in `checks/gate_cut_boxes.py`), each measurement with epsilon / u above 0.2 votes. Its
vote is epsilon / u times its change along each parameter over its largest change. The run does not use this rule.

The test used the 13 pieces that the run cut at the end of round 1. In round 2, their halves got samples of the
measurements with epsilon / u above 0.2. Thus these samples fill all of each piece. For each of the 17 parameters,
the test fitted the quadratics in the two halves of a cut along that parameter. The ratio is epsilon of the half
over epsilon of the piece, for 1080 pairs of a piece and a measurement.

| Rule for the cut parameter | Geometric mean of the ratio | Ratio of 0.5 or less | Cuts in a row for one tenth of epsilon | Same parameter as the best |
|---|---|---|---|---|
| Rule of the run | 0.77 | 19 % | 8.9 | 6 of 13 |
| Epsilon weights | 0.76 | 21 % | 8.2 | 7 of 13 |
| Measurement with the largest epsilon / u alone | 0.75 | 21 % | 7.9 | 8 of 13 |
| Best parameter for each piece | 0.68 | 26 % | 6.1 | 13 of 13 |

- With the rule of the run, the test gives the ratio of round 2 again (0.77).
- The rule with epsilon weights chooses the parameter of the run (row 25) for 12 of the 13 pieces. It makes the
  ratio smaller only from 0.77 to 0.76.
- Even the best parameter gives a ratio of 0.68 for each cut, thus 6.1 cuts in a row for one tenth of epsilon. The
  test chose this parameter from the same data, thus no rule can do better on these pieces.
- A cut makes a piece smaller along one of 17 parameters. The error of a quadratic comes from all parameters, thus one
  cut removes only a small part of it.

Thus the cut rule is not the cause of the slow decrease of epsilon. The rule with epsilon weights gives no useful gain.

### Gate test 4: a global search of the allowed box (design, 2026-12-13)

**Why.** Gate test 3 looks only near the known fitting points. Thus it can prove a range only for the part of F that
contains these points. F can have other parts (islands) in the allowed box. Also, gate test 3 gives no proven range
until all faces pass.

A global search tests all of the allowed box, and it removes each piece where the relaxation
shows that no point of F can be. The pieces that stay contain all of F, if epsilon is a bound of the error of the
quadratics. Thus the range of the pieces that stay is a proven range at the end of each round.

The first gate test was a global search with one piece and no cuts. It removed nothing from 14 of the 17 parameters
(epsilon / u: median 1.30, largest 37). Gate test 4 adds cuts, and it starts from the pieces of the new-piece run.
All rules of the test apply to each system: no rule names a measurement, a parameter or a type of signal.

**The steps** (`checks/gate_global_search.py`, GRI-Mech 3.0):
1. The start. The 52 pieces of the new-piece run fill the outer box, which is 2.4 × 10⁻⁷ of the allowed volume. The
   rest of the allowed box is 21 slabs (`new_part_boxes` from the outer box to the allowed box). Each slab has 8.3 ×
   10⁻⁷ to 0.54 of the allowed volume. In this test, the 52 pieces stay, and they give their box limits.
2. The measurements of a slab. A slab gets 20 pilot samples with all 429 measurements. For each measurement, the
   smallest |miss| / u at the pilot samples shows how well that measurement can remove the slab. The 40 measurements
   with the largest value are the set of the slab. A pilot sample where the group fits is a new fitting point.
3. The removal test. Uniform samples fill the slab to 642, with the measurements of the set only. The quadratics and
   epsilon are those of gate test 3. When the relaxation of the slab with u + epsilon (with the RLT conditions) has
   no solution, the test removes the slab. A relaxation with fewer measurements has more solutions, thus a removal
   with the set is also a removal with all 429 measurements.
4. A slab that stays. The local search on the quadratics finds the point of the slab with the smallest largest
   |q_i| / u_i. Direct simulation with all 429 measurements tests this point:
   - The group fits: the point is a new fitting point.
   - The group does not fit: the point becomes a sample. The 20 measurements with the largest miss at the point that
     are not in the set join the set, and the samples of the slab get their misses.
   Then the slab is cut into two halves, with the cheap cut of gate test 3. The cut goes along one parameter. For
   this parameter, the relaxed bound of the slab is farthest outside the range of the fitting points (over the
   allowed width).
5. The proven range at the end of each round. For each parameter, it goes from the lowest to the highest relaxed
   bound of the pieces that stay. A piece without quadratics gives its box limits.
6. The test stops after 3 rounds, at 3 000 000 simulations, or at 200 pieces.

Round 0 costs about 21 × (20 × 429 + 642 × 40) = 720 000 simulations. At the rate of round 2 of the new-piece run,
this is about 2 hours on the laptop.

The known fitting points test epsilon. Each of them must be in a piece that stays. A removed piece that contains a
fitting point shows that epsilon is not a bound.

The report of each round gives:
- the pieces that stay, the removed pieces, and the removed share of the allowed volume;
- the measurements of each piece, and epsilon / u;
- the proven range of each parameter, over the allowed width and over the verified width;
- the new fitting points, the simulations and the time.

The decision rule (written before the run):
- **The global search works** when round 0 removes at least 11 of the 21 slabs, and no removed piece contains a
  fitting point. Then the next step is a longer run on the cluster.
- **The global search is too coarse** when round 0 removes fewer than 6 of the 21 slabs, and after round 2 the
  removed share is less than half of the allowed volume. Then large pieces have the problem of the first gate test.
  The report then gives an estimate of the cost before more work.
- **Epsilon is not a bound** when a removed piece contains a known fitting point. Then the error estimate must change
  before other work.
- **F has a part that gate test 3 did not see** when a new fitting point is outside the outer box. The report gives
  the point, and you decide.
- The report gives all other results, and you decide.

**The result of round 0** (`results/minimal/gate_global_search/GRI-Mech_3.0/`, 2026-12-13):

| Item | Result |
|---|---|
| Slabs removed | 1 of 21 (4.1 × 10⁻⁶ of the allowed volume) |
| Removed pieces that contain a fitting point | 0 |
| New fitting points | 0 |
| Relaxations with a solver error | 0 |
| Proven range / allowed width | 1.0 for all 17 parameters |
| Proven range / verified width | 1.2 to 84 |
| Epsilon / u of a slab | median 0.004 to 5.1; largest 1.7 to 53 |
| Simulations and time | 960 040 in 6.1 hours |

At the best point of each slab, the quadratics gave a largest |q| / u of 0.77 to 1.38. Direct simulation gave a
largest |miss| / u of 2.4 to 8.5 at the same points. Thus the quadratics are not accurate in large pieces, and the
relaxation with u + epsilon removes almost nothing.

Round 0 removed fewer than 6 slabs. Thus the first condition of "too coarse" is true. We stopped the test in round 1
(your decision, 2026-12-13). Thus the second condition has no test. Each cut makes epsilon about 0.73 times smaller.
Thus two more rounds give a median epsilon / u of about 1.8 in the two largest slabs, which is still too large.

**The conclusion.** With these quadratics, no proven range is possible in the allowed box of GRI-Mech 3.0. A
narrower box from evaluated uncertainties does not help much. The allowed box already contains the ranges of Nagy et
al. (2015) for rows 0, 1, 6, 12 and 13. Nagy gives no range for k0(Ar) or for the collider ratios. The result
that we can get is the verified range. The next work is the corner walk (the section below).

### The corner walk stops short (2026-12-13)

**What happens.** In the cluster run of 2026-12-10, the 34 walks of GRI-Mech 3.0 went only 0.023 to 0.074 of the
allowed width. Each walk had a rejected step in every round, and each walk stopped after 6 or 8 rounds. The gate
tests later found fitting points much further out. For example, a fitting point has row 6 at 31.357, but the walk
stopped at 30.784. Thus the verified ranges of step 9 are too narrow.

**The cause.** At the start point, 4 measurements were at 0.9995 to 1.0000 u. The linear program kept them on the
edge. Direct simulation changed them by 0.0001 to 0.0017 u, and this put them outside.

**The change** (`minimal/walk_to_corners.py`, minimal/README.md limitation 3):
1. A first linear program moves the measurements outside their band back inside it.
2. Each measurement has an edge margin of 0.01 u at the first radius. The margin becomes smaller with the radius.
3. A step never moves p_k back. In the low walk, p_k goes down or stays. In the high walk, p_k goes up or stays.
4. The radius becomes two times larger only after a step that moves p_k.

**The test** (`checks/check_walk_back_inside.py`, two corners, 12 rounds each):

| Corner | Old walk | New walk | Furthest known fitting point | Allowed end |
|---|---|---|---|---|
| row 6, high | 30.784 | 31.537 | 31.357 | 31.589 |
| row 12, high | 32.256 | 32.667 | 32.667 | 32.667 |

The group fits at both new corners in a new direct simulation. Each walk used about 160 000 simulations and 21
minutes on the laptop. The new walk went 7 to 9 times further than the old walk.

**Next.** Run steps 8.2 and 9 again for the three mechanisms, with the new walk. A walk can use 40 rounds. Each round
costs about 15 000 simulations for GRI-Mech 3.0. Thus GRI-Mech 3.0 alone can need up to 20 million simulations
(34 walks), and the run must be on the cluster.

**Done, and the next run (2026-12-18).** The cluster ran the 40-round walks for the three mechanisms. 15 of 114 walks
stopped at 40 rounds. 6 walks stopped because the trust square became smaller than END_TOLERANCE, but another walk
found a point 0.003 to 0.118 of the allowed width further on their side. These 21 walks continue in the next cluster
run (`minimal/run_continue_walk_mpi.slurm`). Each walk begins at the farthest known point on its side and can do 100
rounds in all. The other 93 walks do not run again. If each walk does all its rounds, the run needs at most 4.2
million (GRI-Mech 3.0), 15.1 million (Burke H2) and 6.8 million (Glarborg 2018) simulations. At the speed of the
40-round jobs, this is at most about 4, 20 and 9 hours.

**Result of the continuation run (2026-12-19).** The cluster continued the 21 walks. All 21 walks stopped because the
trust square became smaller than END_TOLERANCE. No walk used 100 rounds. The longest walk (Burke H2, row 80 high) used
94 rounds. The jobs took 44 minutes (GRI-Mech 3.0), 4.5 hours (Burke H2) and 1.9 hours (Glarborg 2018).

No verified range became narrower. These ranges became wider by more than 0.03:

| Mechanism | Row | Rate | Verified range, 40 rounds | Verified range, 100 rounds |
|---|---|---|---|---|
| GRI-Mech 3.0 | 6 | H + HO2 = H2 + O2, ln k | 29.327 to 31.589 | 29.108 to 31.589 |
| GRI-Mech 3.0 | 12 | H + HO2 = OH + OH, ln k | 30.910 to 32.667 | 30.830 to 32.667 |
| Burke H2 | 37 | H + O2 = O + OH, ln k | 28.503 to 28.568 | 28.503 to 28.618 |
| Burke H2 | 41 | H2 + OH = H + H2O, ln k | 28.189 to 28.607 | 28.151 to 28.607 |
| Burke H2 | 80 | HO2 + O = O2 + OH, ln k | 29.934 to 31.072 | 29.934 to 31.725 |
| Burke H2 | 83 | HO2 + OH = H2O + O2, ln k | 29.900 to 31.330 | 29.770 to 31.330 |
| Glarborg 2018 | 22 | H + O2 = HO2, F_cent | 0.300 to 0.659 | 0.300 to 0.700 |
| Glarborg 2018 | 25 | H + O2 = HO2, ln k0(Ar) | 35.418 to 35.773 | 35.378 to 35.775 |

The run wrote the verified ranges again to `results/minimal_new_walk/`. The 40-round walk files are in
`results/minimal_new_walk/<stem>_walks_40_rounds/`.

The continuation run does not remove the conflict with the rate network. With the network on, the verified ranges of
H + O2 = O + OH are outside the network ranges in all three mechanisms.

### Step 9.2: widen the allowed ranges until the data define the ends (design and build, 2026-12-21)

**Why.** Step 9 now marks each end of a verified range that is at the allowed limit of its parameter
(`at_allowed_limit` in `<mechanism>_verified.csv`). The 100-round run has 6 of 34 such ends (GRI-Mech 3.0), 10 of 42
(Burke H2) and 11 of 38 (Glarborg 2018). These ends come from our rule for the allowed range, not from the
measurements. 25, 32 and 27 other ends are at a corner where another parameter is at its allowed limit. Thus a wider
allowed range can also move these ends.

**The step** (`minimal/widen_allowed.py`, driver `widen_allowed_ranges` in `minimal/main.py`):

1. Screen. An end at its own allowed limit gets a wider limit on that side. A limit at its cap does not move. A limit
   from the rate network does not move, because direct k data set it.
2. Widen. One pass of the step moves the limits of the screened sides. The first move of a side is ln 2 (F_cent:
   0.1).
3. Use the result of the pass before. If the end follows the limit to its new value, the data did not stop the end
   inside the step. Then the next step of that side is two times the step before. If the end stops inside the new
   limit, the data define it, and the side does not widen again.
4. Cap. A limit of ln k, ln k0 or a collider ratio moves at most ln 10 beyond its step-4 value. F_cent stays from
   0.05 to 1.0. An end at its cap shows that the data do not bound that side within the cap.
5. Walk again. A walk continues when the farthest known point on its side has some parameter at a limit that moved.
   Each continued walk can do 100 new rounds. Then step 9 runs again, and the step goes back to item 1.

A side that the data never stop thus moves ln 2, then ln 4, and then to the cap (three passes). F_cent moves 0.1,
then 0.2, and then to its cap.

**Decisions (the user, 2026-12-21).**

- The step and the cap: two times per pass, cap of ln 10 beyond step 4.
- The step grows from the result of the pass before (the user asked for a step from the growth of the verified
  range).
- The group of step 8.1 stays. The wider ranges can let more measurements fit, but this step does not look for them.
- A limit from the rate network does not move.
- The step is off by default (`widen.widen_allowed: false`).

**Output.** `<out>/<mechanism>_allowed.csv` has the limits now, the step-4 limits, the caps and the status of each
side: "step 4", "widened", "cap" or "network". `<out>/<mechanism>_widenings.csv` has one row for each limit that
moved. The verified table gets `low_limit_status` and `high_limit_status`. Steps 8.2, 9 and 10 read the limits from
`<mechanism>_allowed.csv` when it exists. `results/parameters/parameters.csv` keeps the step-4 limits.

**Checks.**

1. Without simulation, on the 100-round results, the first pass moves exactly the marked ends: 6, 10 and 11
   sides. If the ends follow the limits again, the steps become ln 4 (F_cent 0.2). After three passes, all of
   these sides are at their caps.
2. After the first pass, 31 of 34 walks (GRI-Mech 3.0), 42 of 42 (Burke H2) and 38 of 38 (Glarborg 2018) continue.
   Rows 0 and 67 are at their allowed limit at most corners, thus almost every corner has a limit that moved.
3. The loop test ran step 9.2 on a copy of the GRI-Mech 3.0 results, with step 9 in direct simulation and a test
   walk that does not move. The first pass moved the 6 sides, and 31 walks continued. Then no end was at its limit,
   and the step stopped. A second run of the step continued no walk and moved no limit. Each walk file kept its
   simulations and recorded the new limits. With `widen_allowed: false`, the step does nothing.

**Cost.** In the 100-round run, a continued walk did about 12 new rounds. With 12 rounds for each continued walk, one
pass needs about 5.4 million simulations (GRI-Mech 3.0), 9.2 million (Burke H2) and 7.5 million (Glarborg 2018).
At the speed of the cluster jobs, this is 4.4, 12.4 and 10.0 hours. Three passes take about 13, 37 and 30 hours.

If walks use many more rounds, a job stops at the 3-day limit. Then submit it again: it continues the walks that did
not end.

**Run.** `sbatch minimal/run_widen_mpi.slurm "<mechanism>"` for each mechanism. The job copies the 100-round results
from `results/minimal_new_walk` to `results/minimal_widen` before the first run, and it changes only the copy.

### The VCM check of the measurements that step 8.1 leaves out (after gate test 3)

**Why.** Step 8.1 finds the largest group of measurements that fit at one point. This is a maximum feasible
subsystem. It leaves out 221 of 650 measurements (GRI-Mech 3.0), 216 (Burke H2) and 219 (Glarborg 2018). The step
gives only "in the group" or "out". It does not give these three things:
1. The distance of each measurement that is out. A measurement that misses by 0.02 u and a measurement that misses
   by 5 u are both "out".
2. The effect of our allowed bounds. A measurement can be out because an unknown must go past its allowed limit.
   These limits (÷2 and ×2 for the collider ratios, F_cent ± 0.2) are our rule, not evaluated uncertainties.
3. A proof. Step 8.1 uses a linear model in a trust square from the published point. It does not prove that the
   group is the largest, or that the full set cannot fit.

The vector consistency measure (VCM) of B2BDC gives these three things (Hegde et al., arXiv 1701.04695, eq. 4.9).
It gives each measurement and each parameter bound a relaxation. Then it finds the point where the sum of the
relaxations is smallest.

**What stays.** Step 8.1 stays. The VCM with the 1-norm is the convex form of the maximum feasible subsystem (the
0-norm, eq. 4.1). The paper shows that the 1-norm can select the wrong measurement (section 4.2). With 4 wrong
measurements, it usually selected the 4 and about 4 more.

Thus step 8.1 selects the group, and the VCM check only
reports. The check does not change the group, a measurement or an uncertainty.

**What the check does.**
- The quadratics come from the pieces of the refine loop, where they are valid. Gate test 1 showed that quadratics
  on the full allowed box have a median error of 1.3 u, and thus the check does not use them.
- The samples of the pieces have misses only for the group. Thus the check simulates the measurements that are
  out at the same samples, and it fits their quadratics and epsilon.
- Run 1: the measurements of the group cannot change (null coefficients). Each measurement that is out has a
  relaxation Δ_i ≥ 0 in units of u_i: |q_i(w)| ≤ u_i (1 + Δ_i) + epsilon_i. The program finds the smallest sum of
  the Δ_i.
- Run 2: as run 1, and each allowed bound that the outer box touches also has a relaxation, in units of the allowed
  width. Only such a bound can keep a measurement out of the group. The result shows if a measurement fits only past an
  allowed bound.
- The lower bound of each sum comes from the semidefinite relaxation (with the RLT conditions, as in gate test 3).
  The upper bound comes from a local search on the quadratics (SLSQP). Direct simulation at the point of the local
  search tests the relaxations.

**The code.** Each equation of the paper has one function that does the equation exactly as the paper writes it.
The function has the same variables, objective and constraints as the equation. The description at the top of the
function gives the equation.
- One function does the VCM with relaxation coefficients (eq. 4.9).
- One function does its semidefinite lower bound (eq. A.7).
- A test shows that these functions give the result of the linear example of the paper (section 4.2 and appendix C:
  δ* = (0.75, 0) for r = (2, 1) and α = 4).
- Our additions are separate functions that use the exact functions: epsilon in the bands, the RLT conditions and
  the direct simulation of the local point. An addition does not change an exact function.

**The report.** One row for each measurement that is out:
- the source file, the temperature, the pressure and the mixture;
- the relaxation Δ_i of run 1 and of run 2, and epsilon_i / u_i;
- the miss in direct simulation at the point of the local search.
A relaxation smaller than epsilon_i / u_i shows nothing, because the quadratic cannot resolve it. The report says
this. One row for each allowed bound with a relaxation larger than zero.

**The use.** The report gives a list of sources to examine, with the distance of each source from the group. We do
not make the group larger with these results. We do not change an uncertainty without data that supports the
change. The relaxations are not unique, thus a person decides about each source.

**The cost.** The measurements that are out need simulations at the samples of each piece. For one piece of 642
samples in GRI-Mech 3.0, this is 642 × 221 = about 142 000 simulations. Each semidefinite program has the
measurements of the group and the measurements that are out (650 in total). The number of pieces after gate test 3
gives the full cost.

**When.** After gate test 3, and after you start the next limitation of the minimal code.

**A change of the design (2026-12-14).** The pieces of gate test 3 do not have the quadratics that this design needs.
Of the 52 last pieces, 48 never got their own quadratics, and these 48 pieces have 97 % of the volume of the outer
box. Most pieces have only 76 to 337 samples, and a quadratic in 17 parameters has 171 terms. Thus the semidefinite
lower bound needs new samples of all 650 measurements: about 52 × 642 × 650 = 22 million simulations. You chose
the local form first.

**The local form** (`checks/vcm_left_out.py`, `checks/vcm_equations.py`):
- `vector_consistency_measure` does eq. 4.9 of the paper exactly, for affine models. For affine models, eq. 4.9 is a
  linear program. `checks/check_vcm_equations.py` gives the results of the paper for its linear example. These
  are δ* = (0, 1) and (0, 7/3) for r = (1, 1), and δ* = (0.75, 0) for r = (2, 1).
- The models are linear models from direct simulation in a trust square, as in the walk of step 8.2. These are our
  additions. A point stays only when the whole group fits there in direct simulation, and when the sum of the true
  relaxations becomes smaller.
- Run 1: the allowed bounds cannot change. Run 2: they can change, in units of the allowed width.
- The sum is an upper bound of the VCM. The check gives no lower bound, thus it proves nothing about a smaller sum.

**The result of the local form** (GRI-Mech 3.0, `results/minimal/vcm_left_out/GRI-Mech_3.0/`):

| Item | Run 1 | Run 2 |
|---|---|---|
| Sum of relaxations at the start | 272.09 | 270.35 |
| Sum of relaxations at the end | 270.35 | 269.62 (269.44 from measurements, 0.18 from bounds) |
| Measurements out that fit at the end | 4 of 221 | 4 of 221 |
| Rounds, simulations, time | 20, 234 000, 39 minutes | 20, 234 000, 37 minutes |

The start is the known fitting point with the smallest sum. The step 8.1 point has a sum of 280.93. Neither run
reached its stop condition. In the last rounds, the sum became smaller by about 0.035 for each round.

The relaxations of the 221 measurements (run 1), in units of u:
- 13 are at most 0.1, 66 are at most 0.5, and 126 are at most 1.
- The median is 0.86, and the largest is 6.96.
- For 147 measurements, the simulated delay is too long. For 74, it is too short.

The sources with the largest mean relaxation (run 1):

| Source | Out | Mean Δ | Largest Δ | Simulated delay too long | T (K) | p (atm) |
|---|---|---|---|---|---|---|
| Fujimoto 1967 | 15 | 4.32 | 6.96 | 2 of 15 | 1000 to 1335 | 1.3 to 2.7 |
| Asaba 1965 | 37 | 1.65 | 4.30 | 37 of 37 | 1428 to 2554 | 0.23 to 0.46 |
| Chaumeix 2007 | 17 | 1.57 | 2.68 | 17 of 17 | 1164 to 1519 | 2.0 to 2.2 |
| Wang 2003 | 37 | 1.21 | 3.64 | 21 of 37 | 1011 to 1252 | 4 to 16 |
| Herzler 2009 | 10 | 1.10 | 4.12 | 4 of 10 | 1047 to 1718 | 1.0 to 19 |
| Petersen 2003 | 12 | 0.73 | 2.10 | 12 of 12 | 1026 to 1753 | 1.0 |
| Schott 1958 | 11 | 0.20 | 0.59 | 11 of 11 | 1154 to 1836 | 0.7 to 2.0 |

**What the result shows.**
1. The allowed bounds do not keep these measurements out. In run 2, two parameters went past their allowed bound
   (row 12 by 0.065 of the width, row 67 by 0.11). This made the sum smaller by only 0.73 of 270.
2. The 17 active parameters cannot move these measurements into the group. In 40 rounds, the sum became smaller by
   only 2.5, and only 4 of 221 measurements fit at the end.
3. In 4 sources, all misses have the same sign. Thus each of these sources misses as one set. A cause that acts on
   one source (for example the signal definition, the time zero or a pressure rise) can give such a pattern. The
   rate parameters act on all sources. This is a list of sources to examine, not a proof of an error. The
   relaxations are not unique (section 4.2 of the paper).

### Gate test 5: an adaptive partition of the allowed box (design, 2026-12-14)

**Why.** You chose the adaptive partition (2026-12-14). Gate test 4 was a first form of it, but it had two limits:

- The 52 pieces of gate test 3 kept their box limits. Thus no proven range could become narrower than the outer box
  of gate test 3: 1.2 to 6.8 times the verified width.
- Each round worked on all pieces. Round 0 used 960 040 simulations for 21 slabs in 6.1 hours.

**What is different from gate test 4.**

1. **All pieces are equal.** The start is the 52 pieces of gate test 3 and the 20 slabs that gate test 4 did not
   remove. The pieces fill the allowed box. Thus the proof needs no face test, and no part of F can be at a place
   that the test does not see. The only condition of the proof is that epsilon is a bound of the surrogate error
   (section "How a surrogate is used").
2. **The ends decide the work.** The proven range of a parameter goes from the lowest to the highest relaxed bound
   of the pieces that stay. A piece without quadratics gives its box limits. Only a piece that gives an end can
   change a range. Thus each round works only on these pieces: for each of the 34 ends (17 parameters × 2), the
   largest piece that gives that end.
3. **The point of the relaxation tests the surrogates.** For each end, direct simulation with all measurements tests
   the point of the relaxation at that bound:
   - If the group fits, the point is a new fitting point. The work on this end stops, because a fitting point at
     the end shows that the end cannot move.
   - If the group does not fit, the error of each quadratic at the point is |q_i − miss_i|. When it is more than
     epsilon_i, epsilon_i becomes 1.2 times this error, as in step 10. The ADDED_MEASUREMENTS (20) measurements
     with the largest |miss| / u join the set of the piece.
4. **The cut rule.** A piece that stays is cut into two halves. The cut goes along the parameter with the largest
   change of the measurement that has the largest error at the point of item 3. In the epsilon-per-cut test, the
   median ratio of epsilon was 0.69 for this rule and 0.91 for other cuts.
5. **The saved samples.** Gate tests 1, 3 and 4 saved 8.4 million misses of GRI-Mech 3.0. Each piece uses all saved
   samples inside it. New samples only fill a piece to 642 samples for each measurement of its set.
6. **Weak conditions stay.** A measurement with epsilon above 0.3 u keeps its condition (rule 5, third choice). The
   report lists these measurements for each piece.

**The cost.** Gate test 4 did 43.6 simulations per second on the laptop. A half gets about half of the samples of
its piece. Thus it needs about 321 new samples for each of its 40 to 60 measurements: 13 000 to 19 000 simulations.
One round with 34 pieces and 2 halves for each piece needs 0.9 to 1.3 million simulations: 6 to 8 hours on the
laptop.

The first round can need more, because 48 of the 52 pieces of gate test 3 have no quadratics.

**The test.** GRI-Mech 3.0 only, because the saved samples are for this mechanism. The test stops at the first of
three limits: 3 rounds, 3 000 000 simulations (about 19 hours on the laptop), or a removed piece with a known fitting
point. A stopped test can continue from its saved state.

The report of each round gives:
- each end: the proven end, the verified end, and the part of the gap that the round removed (the gap is from the
  allowed end to the verified end);
- the pieces that the round worked on, the removed pieces, and the removed part of the allowed volume;
- the new fitting points, the changes of epsilon at the points of item 3, and the weak conditions;
- the simulations and the time.

**The decision rule (written before the run).**
- **The partition works** when, after 3 rounds, at least 10 of the 34 ends move in by 10 % of their gap or more, and
  no removed piece contains a fitting point. Then the next step is a longer run on the cluster or on OSPool.
- **The partition is too slow** when fewer than 4 ends move in by 10 % of their gap. Then a proven range of
  GRI-Mech 3.0 costs too much. The result for GRI-Mech 3.0 is the verified range, and the next test is Burke and
  Glarborg. On the hand-worked example, their largest epsilon / u was 0.649 and 0.326.
- **Epsilon is not a bound** when a removed piece contains a known fitting point. Then the error estimate must
  change before other work.
- The report gives all other results, and you decide.

### Gate test 5: the result (2026-12-15)

**The result.** The partition is too slow. After 3 rounds, 0 of the 29 open ends moved. The largest part of a gap
that a round removed was 7 × 10⁻¹¹. Thus the result for GRI-Mech 3.0 is the verified range. The other 5 ends of
the 34 had no gap to close at the start.

**The run.** The code is `checks/gate_partition.py`. The results are in `results/minimal/gate_partition/GRI-Mech_3.0/`
(rounds.csv, ends.csv, pieces.csv, points.csv, state.pkl). The run stopped at its limit of 3 rounds.

| Round | Pieces worked on | Pieces fitted | Simulations | Seconds |
|---|---|---|---|---|
| 0 | 1 | 1 | 18 640 | 338 |
| 1 | 2 | 3 | 80 200 | 3 771 |
| 2 | 3 | 5 | 156 768 | 3 997 |
| All | | 9 | 255 608 | 8 106 |

The run used 8.5 % of its budget of 3 000 000 simulations. No round removed a piece. The only removed piece is
slab 100 of gate test 4 (4.1 × 10⁻⁶ of the allowed volume). No removed piece contains a fitting point.

**Why the ends did not move.**

1. **One piece gives most ends.** Item 2 works on the largest piece at each end. Slab 116 (0.54 of the allowed
   volume) gave most of the 29 ends. Thus each round worked on 1 to 3 pieces, not on up to 34.
2. **Many pieces give each end.** An end moves only when all pieces at that end move or go. After round 2, the
   number of pieces at an end has a median of 16. It is 72 to 75 for the low ends of rows 1, 27 and 34. It is 1
   for the high end of row 37 and the low ends of rows 38 and 67. Of the 75 pieces that stay, 69 have no quadratics
   and give their box limits.
3. **A cut makes epsilon smaller only by a small amount.** The table gives epsilon / u for the pieces with all 429
   measurements. Each cut makes the median approximately 10 % smaller. In these pieces, 260 to 284 of the 429
   conditions are weak (epsilon above 0.3 u).

| Piece | Part of the allowed volume | Epsilon / u, median | Epsilon / u, largest | Weak conditions |
|---|---|---|---|---|
| 116 | 0.54 | 0.96 | 56.7 | 273 |
| 117, 118 (halves of 116) | 0.27 each | 0.92, 0.80 | 9.8, 33.7 | 268, 268 |
| 119, 120 (halves of 117) | 0.13 each | 0.74, 0.80 | 9.8, 9.8 | 263, 260 |
| 111 | 0.14 | 1.35 | 70.5 | 284 |

The slabs with fewer measurements in their set had a larger median: 3.48 (slab 115), 2.55 and 3.07 (its halves).

4. **The relaxed bounds are far from F.** Item 3 tested 83 points of the relaxation. No point fits. The largest
   |miss| / u at a point has a median of 8.1 and a smallest value of 2.3. Thus the surrogates with epsilon reach the
   box limits where the true misses are large.

**Epsilon at the points.** At 4 of the 83 points, the error of a quadratic was more than its epsilon. Epsilon grew
9 times in total. The largest error at a point was 19.3 u (piece 111). No removed piece contains a fitting point.
Thus the rule "epsilon is not a bound" did not apply, but the held-back error is not a safe bound in large pieces.

**The cost of more rounds (an estimate, not a measurement).** The median epsilon / u must go from 0.77 to 0.3. At
10 % for each cut, this needs about 9 more cuts on each line of halves. Then each of the 75 pieces becomes about
2⁹ = 512 pieces.

One fit used about 500 new samples for 60 measurements: 30 000 simulations. The total is about
1.2 × 10⁹ simulations, approximately 300 days on the laptop. A piece far from F can go before it is that small.
Thus the true cost is smaller, but the run gives no sign of a removal.

**A fix during the test.** In the first small test, a new piece without quadratics filled all its measurements.
Round 0 then used 105 963 simulations. After the fix, a new piece fills only its first set, and round 0 used
9 202 simulations for slab 116.

**What stays open.**
- The three ends with one piece (row 37 high, rows 38 and 67 low) can show if a removal works. A continuation from
  state.pkl can test them. This does not change the result for GRI-Mech 3.0.
- The decision rule gives Burke and Glarborg as the next test. This test waits for your decision.

### The corner walk on the laptop: the figures (2026-12-15)

**The run.** The cluster is down. Thus steps 8.2 and 9 for GRI-Mech 3.0 run on the laptop, with the new walk and a
limit of 12 rounds for each walk. Step 10 does not run.

The job is `minimal/jobs/new_walk_gri_laptop.yaml`. The
results go to `results/minimal_new_walk/`. Each walk takes approximately 19 minutes. The run ended on 2026-12-16
with all 34 walks. It stopped two times (a laptop restart and the end of a session) and continued from the saved
walk files. The figures below use all 34 walks.

**The shape and its corners.** F is the set of points of the 17 active parameters where all 429 measurements of the
group fit. Each measurement gives F two walls: miss = +u (the simulated delay is too long) and miss = −u (the
simulated delay is too short). The allowed range of each parameter gives two flat walls.

The low corner of
parameter k is the point of F with the smallest p_k that the walk finds. The high corner has the largest p_k. The
verified range of p_k goes from the p_k of the low corner to the p_k of the high corner. Thus the range is the
shadow of F on the axis of p_k.

**The figures.** The code is `figures/walk_corners.py`. It reads only result files and makes no simulations.

| Figure | What it shows |
|---|---|
| `figures/walk_corners_overview` | For each parameter, the start point and a bar from the start point to each corner. The axis is the position in the allowed range. |
| `figures/walk_one_path_parameter_0_low` | (a) The path of one walk, on p_k and on the parameter that moved most. (b) The largest \|miss\| / u at each tested point. |
| `figures/walk_corner_shape_parameter_0_low` | A cut through F at the corner, in the same plane. The other 15 parameters stay at their corner values. |
| `figures/walk_projection_rows_0_12` | The start point and the 34 corners, on the plane of rows 0 and 12. The dashed rectangle gives the verified ranges of the two rows. A ring marks the point that sets each side. An arrow gives the net move of a walk, not its path. |
| `figures/walk_planes_rows_0_12_35` | The three planes of rows 0, 12 and 35. Green points are the 476 tested points that fit: they are known points of F. Triangles are the corners of the walks of the three rows. |
| `figures/walk_3d_rows_0_12_35` | A solid on rows 0, 12 and 35: the convex hull of the 473 known points of F. The view is from azimuth 35° and elevation 25° (`figures/walk_3d_view_choices.png` gives nine views). |

The cut uses the linear model from the last slopes of the walk (central differences in the walk file). At the
tested points within 0.04 of the allowed width from the corner, the error of this model is at most 0.003 u.

**What the figures show for the low corner of row 0.**

1. **The walk moves along F.** Row 0 goes from 28.925 to 28.717 (−0.075 of the allowed width). Row 12 goes up by
   0.265 of its width, to its allowed high. All 11 tested points fit, at 0.990 to 0.996 u. No step was rejected.
2. **Many walls meet at the corner.** At the corner, 18 measurements are within 0.98 u of a wall. Rows 12 and 67 are
   at their allowed high. Thus 20 walls touch the corner. In 17 dimensions, 17 walls are sufficient to fix a point.
3. **In the cut, F is a narrow channel.** A +u wall (Herzler_2009_st_p15.9atm, point 11) and a −u wall
   (Naumann_2011_st_p18bar, point 7) have the same slope sign. Thus a smaller row 0 fits only with a larger row 12.
   This is why the path in the walk figure goes up and to the left.
4. **The tip of the channel is at a box wall.** The tip is where the Herzler wall meets the allowed high of row 12,
   at 28.7154. The corner is at 28.7174. The walk keeps an edge margin, and it stopped at its limit of 12 rounds.
5. **The cut is not all of F.** In the cut, row 0 goes only from 28.715 to 28.733. But the high walk of row 0 went to
   29.061. That walk also moved the other 15 parameters. Thus each corner has its own cut. The projection is the
   figure that shows all corners together.

**What the projection shows (34 walks).** Row 0 goes from 28.717 to 29.061. Row 12 goes from 31.375 to 32.667.
The low end of row 12 does not come from the low walk of row 12. That walk stopped at 31.579. The end at 31.375
comes from the high walk of row 35 (the ring at the bottom of the figure).

17 of the 34 corners are at the allowed high of row 0.

**The three planes of rows 0, 12 and 35.** F cannot be drawn as a solid. A linear model at the start point misses
the real corners by up to 0.6 u. It puts 32 of the 34 corners outside F.

Thus the figure shows only the 476 tested points that fit in direct simulation. In the plane of rows 12 and 35, these points make a narrow diagonal
band. A larger row 12 fits only with a smaller row 35. Thus the high walk of row 35 also goes to a small row 12, and
it sets the low end of row 12.

**Does F have dents?** The 3D figure draws the convex hull of the known points of F. The hull gives the shadow of F
only if each point on a straight line between two points of F is also in F. The check
`checks/check_feasible_set_convex.py` simulated the midpoints of 60 pairs of known points:

| Pairs | Midpoints that fit | Largest \|miss\| / u |
|---|---|---|
| 30 pairs of corners | 9 of 30 | 0.990 to 1.060 |
| 30 pairs of random known points | 24 of 30 | 0.987 to 1.019 |

Two corners simulated again gave the same misses (change 0), so the settings are the same as in the run.

Thus F has dents, but they are shallow. At a midpoint that does not fit, 1 to 4 measurements are outside u, by at
most 6 % of u. The walls of F curve, so a straight line between two corners goes just outside F. Thus parts of the
solid are just outside F. Also, F can go further than the solid, because the walks found only some of its points.

Two of the four ends are at their own allowed limit: the high end of row 0 and the high end of row 12. The two low
ends are inside the allowed box. But the low end of row 0 comes partly from the allowed high of row 12 (finding 4).
The report of step 9 must give this ("What holds each end" in "Checks against a fit for a wrong reason").

### The corner walk on the laptop: the result (2026-12-16)

**Step 9.** All 35 points (the start point and the 34 corners) fit all 429 measurements in direct simulation.

**The ranges.** The table compares the laptop run (new walk, 12 rounds) with the cluster run of 2026-12-10 (old walk,
which stalled after 6 to 8 rounds). The width is a fraction of the allowed width. The files are
`results/minimal/GRI-Mech_3.0_verified.csv` and `results/minimal_new_walk/GRI-Mech_3.0_verified.csv`.

| Row | Parameter | Reaction | Cluster range | Laptop range | Cluster width | Laptop width |
|---|---|---|---|---|---|---|
| 0 | ln k | H + H2O2 <=> H2 + HO2 | 28.783 to 29.061 | 28.717 to 29.061 | 0.101 | 0.124 |
| 1 | ln k | H + H2O2 <=> H2 + HO2 | 28.083 to 28.424 | 27.692 to 28.493 | 0.123 | 0.290 |
| 6 | ln k | H + HO2 <=> H2 + O2 | 30.503 to 30.813 | 29.705 to 31.543 | 0.124 | 0.735 |
| 12 | ln k | H + HO2 <=> OH + OH | 32.041 to 32.280 | 31.375 to 32.667 | 0.130 | 0.699 |
| 13 | ln k | H + HO2 <=> OH + OH | 31.268 to 31.466 | 30.775 to 31.526 | 0.098 | 0.371 |
| 25 | ln k0(Ar) | H + O2 <=> HO2 | 35.348 to 35.461 | 35.334 to 35.477 | 0.071 | 0.090 |
| 26 | ln k0(Ar) | H + O2 <=> HO2 | 35.084 to 35.184 | 35.037 to 35.202 | 0.054 | 0.089 |
| 27 | ln k0(Ar) | H + O2 <=> HO2 | 34.889 to 35.113 | 34.501 to 35.507 | 0.098 | 0.438 |
| 31 | ln k0(H2)/k0(Ar) | H + O2 <=> HO2 | 1.178 to 1.272 | 1.096 to 1.272 | 0.062 | 0.115 |
| 32 | ln k0(H2O)/k0(Ar) | H + O2 <=> HO2 | 3.351 to 3.408 | 3.336 to 3.431 | 0.040 | 0.068 |
| 33 | ln k0(N2)/k0(Ar) | H + O2 <=> HO2 | 0.465 to 0.512 | 0.464 to 0.520 | 0.034 | 0.040 |
| 34 | ln k0(O2)/k0(Ar) | H + O2 <=> HO2 | -0.444 to -0.294 | -0.505 to -0.008 | 0.105 | 0.349 |
| 35 | ln k | H + O2 <=> O + OH | 24.733 to 24.835 | 24.683 to 24.862 | 0.070 | 0.124 |
| 36 | ln k | H + O2 <=> O + OH | 27.241 to 27.255 | 27.239 to 27.260 | 0.010 | 0.015 |
| 37 | ln k | H + O2 <=> O + OH | 28.910 to 29.047 | 28.866 to 29.187 | 0.095 | 0.221 |
| 38 | ln k | H2 + O <=> H + OH | 26.023 to 26.150 | 25.982 to 26.339 | 0.067 | 0.189 |
| 67 | ln k0(Ar) | H2O2 <=> OH + OH | 17.090 to 17.244 | 16.686 to 17.244 | 0.070 | 0.256 |

**What the comparison shows.**

1. **The new walk gives wider ranges.** Each laptop range contains the cluster range. The one exception is the high
   end of row 31: 1.2722 against 1.2723, a difference of 0.0001. The sum of the widths goes from 2.685 to 8.600
   (3.2 times). The median ratio of the widths is 2.3.
2. **Both runs give inner bounds.** Each end is the p_k of a point that fits. A wider inner bound is nearer to the
   true range. Thus the cluster ranges were too narrow, because the old walk stalled.
3. **Five ends are at an allowed limit.** The high ends of rows 0, 12, 27 and 67 are at their allowed high. The low
   end of row 13 is at its allowed low. At these ends, the allowed range sets the end, not the data.
4. **The walks still stop short.** 7 of the 34 ends come from the corner of a different walk, not from the walk of
   that parameter and side. Ends where the own corner has the same value (at an allowed limit) are not counted.

   | End | Own corner | End value | From the walk | Short by (of the width) |
   |---|---|---|---|---|
   | row 6 low | 29.971 | 29.705 | row 35 high | 0.106 |
   | row 12 low | 31.579 | 31.375 | row 35 high | 0.110 |
   | row 27 low | 34.691 | 34.501 | row 37 low | 0.083 |
   | row 38 high | 26.316 | 26.339 | row 31 low | 0.012 |
   | row 36 high | 27.256 | 27.260 | row 37 low | 0.003 |
   | row 6 high | 31.537 | 31.543 | row 38 low | 0.002 |
   | row 35 high | 24.860 | 24.862 | row 25 high | 0.001 |

   Three walks stopped short by approximately 0.1 of the width. Thus a walk with more than 12 rounds can give wider
   ranges. The true ranges can be wider than the laptop ranges.

**Next.** The user decides on the runs for Burke and Glarborg and on the number of rounds.

### The mathematics of steps 8.2 and 9 (2026-12-15)

Step 8.2 uses sequential linear programs in a trust region. Direct simulation tests each step. Step 9 simulates the
group again at the corners and takes the smallest and largest values.

**The problem of step 8.2.** Each active parameter k has two sides. On the low side, a walk finds the smallest p_k
in F. On the high side, a walk finds the largest p_k in F. Thus GRI-Mech 3.0 has 17 × 2 = 34 walks. Each walk
solves this problem:

    minimise p_k (low corner), or maximise p_k (high corner)
    subject to   −u_i ≤ miss_i(p) ≤ u_i   for each measurement i of the group
                 allowed low_j ≤ p_j ≤ allowed high_j   for each active parameter j

Here miss_i(p) = ln(τ_simulated,i(p) / τ_measured,i). Each value of miss_i is one ignition simulation. The
conditions are not linear, and F is not convex. Thus no formula gives the corner, and the walk finds it in rounds.

**One round at the point p** (`minimal/walk_to_corners.py`):

1. **The linear model.** Central differences give the slopes:

       S_ij = [miss_i(p + h_j e_j) − miss_i(p − h_j e_j)] / (2 h_j)
       miss_i(p + s) ≈ miss_i(p) + S_i s

   This needs 2 × 17 simulations of the group (14 586 simulations for GRI-Mech 3.0).
2. **The band.** The band of measurement i is b_i = u_i − margin_i, with

       margin_i = max(curvature_i × r², EDGE_MARGIN × u_i × r / FIRST_RADIUS)

   The radius of the trust square is r. The value curvature_i is the error of the linear model at the last step,
   divided by the square of the step size. Thus curvature_i × r² estimates the second-order term that the linear
   model does not contain. EDGE_MARGIN is 0.01.
3. **The conditions of the two linear programs.** The unknowns are the step s and the excess e_i ≥ 0:

       |miss_i(p) + S_i s| ≤ b_i + e_i,   e_i ≤ the excess of measurement i at p
       |s_j| ≤ r × allowed width_j,   p + s in the allowed box
       s_k ≤ 0 (low corner) or s_k ≥ 0 (high corner)

   s = 0 satisfies all conditions. No measurement goes further outside its band.
4. **Program (a).** When a measurement is outside its band at p, program (a) minimises Σ e_i / u_i. This moves the
   measurements on the edge back inside their band.
5. **Program (b).** Program (b) minimises s_k (low corner) or −s_k (high corner). An added condition keeps
   Σ e_i / u_i at or below the minimum of program (a). Thus the fit comes first, and p_k comes second. HiGHS solves
   both programs.
6. **The test.** Direct simulation gives the misses of the group at p + s.
   - If every measurement fits, the walk moves to p + s. The radius becomes 2 times larger when p_k moved by
     END_TOLERANCE of its allowed width or more. Otherwise the radius becomes half as large.
   - If a measurement does not fit, bisection on the line from p to p + s finds the last point that fits. The walk
     moves to this point, and the radius becomes half as large.
7. **The stop.** The walk stops after MOST_ROUNDS rounds (12 in the laptop run). It also stops when the radius is
   smaller than END_TOLERANCE, or when the programs give no step and the margin is zero.

The walk moves only to points where direct simulation shows that all measurements fit. Thus each corner is a point
of F. The linear model only proposes the steps.

**Step 9** (`minimal/verified_range.py`). Step 9 does not solve a problem. It simulates the group again at 35 points:
the start point and the 34 corners. A point counts only when all 429 measurements fit there. Then

    verified low_k  = the smallest p_k over the points that count
    verified high_k = the largest p_k over the points that count

**What this proves.** The true range of p_k goes from the smallest to the largest p_k over all points of F. We do
not know these two values. But we know one point of F at each end of the verified range:

- At one point of F, p_k is the verified low. The smallest p_k in F cannot be larger than the p_k of a point of F.
  Thus the true low is at or below the verified low.
- At one point of F, p_k is the verified high. Thus the true high is at or above the verified high.

    true low_k ≤ verified low_k ≤ verified high_k ≤ true high_k

Thus the true range contains the verified range: the verified range is an inner bound. Example: at the low corner
of row 0, all 429 measurements fit and row 0 is 28.717. Thus the true low of row 0 is 28.717 or lower.

**What this does not prove.**
- **The ends can be further out.** Sequential linear programs find a local corner at best (a KKT point). A walk with
  a limit of 12 rounds can stop before this point. For example, the low walk of row 0 stopped 0.002 inside the tip of
  its cut. Another part of F can go further. Only an outer bound (the proven range) can show that no point of F is
  further out. Gate test 5 showed that the proven range costs too much for GRI-Mech 3.0 in this allowed box.
- **The values between the ends are not tested.** Step 9 shows that the two ends are points of F. It does not show
  that each value of p_k between them has a point in F.

### Trade-offs between parameters (2026-12-17)

Role: this analysis supports the ranges. It explains why some ranges are wide, and it tells which differences
between the mechanisms the data can settle. It is not a main result. The concept and the chemistry are known.

Code: `tradeoffs/combinations.py`, `tradeoffs/experiment_search.py`, `tradeoffs/two_models.py`, `figures/tradeoffs.py`,
`figures/why_wide.py`, `figures/two_models.py`, `figures/where_to_measure.py`. Results:
`results/tradeoffs/`. Mechanism: GRI-Mech 3.0, cluster run of steps 8.2 and 9 (40 rounds per walk), 17 active parameters, 429
measurements. The results of the laptop run (12 rounds) are in `results/minimal_new_walk_laptop12/`.

#### What a trade-off is

A trade-off is a set of parameters that can change together, and every measurement of the group still fits. One rate
goes up, a partner rate goes down, and their effects on each delay cancel. This occurs when the sensitivities of the
partner rates keep the same ratio in all measurements.

Example: two points of F, the low and the high corner of row 35. Every measurement fits at both points.

| Point | ln k12 (H + HO2 <=> OH + OH) | ln k35 (H + O2 <=> O + OH) |
|---|---|---|
| A (high corner) | 31.099 | 24.875 |
| B (low corner) | 32.607 | 24.677 |
| From A to B | k12 x 4.5 | k35 x 0.82 |

The delays are more sensitive to k35 than to k12 (Naumann 2011, 1083 K: d ln tau / d ln k = -1.01 and -0.32). Thus
a small decrease of k35 cancels a large increase of k12. A trade-off can have more than two parameters. From the low
corner to the high corner of row 12, k12 increases by 5.8 and k6 (H + HO2 <=> H2 + O2) increases by 4.2. The two
channels of H + HO2 increase together, and their effects on the delays almost cancel.

#### What we found

1. Every parameter is in a trade-off (`figures/why_wide.png`). When the other 16 parameters stay
   at the start point, a parameter can move 0.00005 to 0.021 of its allowed width. A direct simulation puts each end
   of these ranges on the edge of F (largest |miss| / u from 0.9999 to 1.0005). The verified ranges are 14 to 407
   times wider.
2. The data fix 8 combinations of parameters and leave 9 open (`figures/tradeoff_combinations.png`). The combinations
   come from the singular value decomposition of the scaled slopes at the start point,
   A_ij = (d miss_i / d p_j) width_j / u_i. Along the fixed combinations, the 786 known points of F spread 0.008 to
   0.068 of the allowed width. Along the open combinations, they spread 0.26 to 1.17.
   - The most fixed combination is k0 of H + O2 (+M) <=> HO2 against k of H + O2 <=> O + OH: the competition of the
     second explosion limit.
   - The most open combination is the two channels of H + HO2 (rows 12 and 6), with rows 67 and 27.
3. A search of 270 new delay conditions (1000 K to 1900 K, 1 atm to 80 atm, Ar or N2, u = 0.2) found conditions
   where one new measurement makes 12 of the 17 ranges narrower (`figures/where_to_measure.png`). The test: the two
   end points of a verified range predict two delays at the condition. When the gap between the two predictions is
   wider than the error bar of the new measurement (separation above 1), the measurement cannot agree with both. Thus
   at least one end point does not fit, and that end of the range is ruled out. Row 12 passes this test only at the
   limit (separation 1.05), because k6 cancels k12 at every condition. A different type of measurement (for example
   the branching ratio of H + HO2) is necessary. One measurement at the best condition (1050 K, 30 atm, phi 1, N2)
   makes 10 ranges narrower (`figures/where_to_measure_map.png`). In Ar, one measurement makes 1 range narrower at
   most. `figures/two_models.png` shows the two end points of row 6 at this condition. All the best conditions that
   pass the test are at 1050 K, with delays of 5 ms to 10 ms. At such delays the pressure rise of a shock tube is large,
   and our model has no pressure rise. Thus these conditions are not recommendations yet.

#### Use in the results

- A wide range does not mean poor data. The report gives the partners of each wide range.
- When two mechanisms differ on a rate, the combinations tell if the data can settle this difference.
- Burke and Glarborg get the same analysis with their cluster runs (40 rounds per walk).

#### The strategy for trade-offs (decided 2026-12-17; step 1 done for GRI-Mech 3.0)

1. Report each trade-off clearly. For each wide range, the report gives:
   - the partners: the other parameters that move with it, from the combination map and from the moves of each
     parameter between the two corners of the range;
   - the combination that the data fix. Example: "k(H + HO2 <=> OH + OH) and k(H + HO2 <=> H2 + O2) can increase
     together; the data fix their combination, but not each rate";
   - what holds each end: the data, or our allowed bound.
   A partner can also be a quantity that is not one of our parameters. Examples are the thermochemistry (fixed to
   ATcT) and an effect of the facility (our model has no pressure rise). For each wide range, the report names this possibility.
2. Constrain the partners with direct measurements and theory.
   - For each partner, find the direct measurements of its rate (for example shock-tube laser absorption or flash
     photolysis) and the theoretical rates (ab initio calculations and master equations). For H2, Nagy et al. (2015)
     is the start.
   - Replace the allowed range of the partner with the narrower range of this work. Then do steps 8.2 and 9 again.
     Thus the data fix the other partners more tightly.
   - Check that F is not empty. If no point fits both the direct value and the ignition data, the two data sets
     disagree. We report this disagreement.
   - Each new walk takes one to two days for each mechanism on the laptop. Thus we constrain only the partners of the
     important wide ranges.
3. Report the joint uncertainty.
   - The main report is the verified ranges and the combination table: the members of each combination, and the
     spread of F along it. These numbers come from F itself.
   - A full covariance matrix needs an even sample of F, for example a random walk inside F with a surrogate model.
     The known points are not such a sample, because they are near the walk paths and the corners. This is a later
     task.

The workflow:

1. For each wide range, list its partners and what holds each end.
2. For each partner, find the direct measurements and the theory, with their uncertainty.
3. Narrow the allowed range of the partner to this uncertainty, do steps 8.2 and 9 again, and check that F is not
   empty.
4. Report which ranges became narrower, which trade-offs remain, and each disagreement between the direct data and
   the ignition data.

Step 1, the result for GRI-Mech 3.0 (2026-12-18, cluster run with 40 rounds per walk): `tradeoffs/partner_report.py`,
report in `results/tradeoffs/GRI-Mech_3.0_partner_report.md`.

- 8 of the 17 ranges are wide (a factor of 1.5 or more on the quantity): rows 6 (9.6), 12 (5.8), 27 (3.4), 1 (2.5),
  13 (2.1), 67 (1.8), 34 (1.7) and 38 (1.7).
- Their own allowed bound holds 5 of their 16 ends: row 6 high, row 12 high, row 27 high, row 13 low and row 67 high.
- The data hold the other 11 ends, with 13 to 18 measurements at the edge. At 10 of these 11 ends, other parameters
  are at an allowed bound. 3 of these 11 ends (row 6 low, row 12 low and row 38 high) come from walks that used all
  40 rounds, thus these ends can be farther.
- Five allowed bounds occur again and again at the end points of all 17 ranges: row 67 high (20 times), row 0 high
  (19), row 13 low (9), row 12 high (8) and row 27 high (4). Thus these bounds are partners of many ranges. Step 2
  starts with them: H2O2 (+M) <=> OH + OH, H + H2O2 <=> H2 + HO2, the two channels of H + HO2, and H + O2 (+M) <=> HO2
  at high temperature.
- The cancelled parts come from the slopes at the start point. Their sum over all parameters is 0.40 to 1.16. The sum
  is farthest from 1 for the narrowest range (row 33: 0.40), because the change of p_k is small there.

#### Literature

Correlated rate uncertainty is known in combustion kinetics: covariance matrices from mechanism optimisation (Nagy and
Turanyi 2011; Varga et al. 2015), the feasible set of Bound-to-Bound Data Collaboration (Frenklach et al. 2004), and
MUM-PCE (Sheen and Wang 2011; Wang and Sheen 2015). The general mathematics is the analysis of "sloppy" models
(Gutenkunst et al. 2007). Our verified range is close to a profile likelihood with hard limits (Raue et al. 2009).

- Frenklach M, Packard A, Seiler P, Feeley R. Int. J. Chem. Kinet. 36 (2004) 57-66.
- Nagy T, Turanyi T. Int. J. Chem. Kinet. 43 (2011) 359-378. doi:10.1002/kin.20551
- Sheen DA, Wang H. Combust. Flame 158 (2011) 2358-2374.
- Varga T, et al. Proc. Combust. Inst. 35 (2015) 589-596.
- Wang H, Sheen DA. Prog. Energy Combust. Sci. 47 (2015) 1-31. doi:10.1016/j.pecs.2014.10.002
- Gutenkunst RN, et al. PLoS Comput. Biol. 3 (2007) e189. doi:10.1371/journal.pcbi.0030189
- Raue A, et al. Bioinformatics 25 (2009) 1923-1929. doi:10.1093/bioinformatics/btp358

### The allowed range from direct and theory k: a rate network (design, 2026-12-18)

**Why.** The allowed range of step 4 is our rule: ÷2 and ×2 about the published values. At 25 anchors, it is the
union of the rule and Nagy (2015). The rule is not evidence.

Many studies measure or calculate k directly, and these studies should set the allowed range. The ignition delays
then make the range narrower inside it. The direct and theory values do not replace the rates of the mechanisms.
They are also not extra constraints beside the ignition delays (your decision, 2026-12-18).

Active Thermochemical Tables (ATcT; Ruscic et al., J. Phys. Chem. A 108 (2004) 9979) solve the same problem for
enthalpies of formation: the studies are redundant, and some disagree. We use the four parts of ATcT:
1. **A network.** The unknowns are the values that we want. Each study gives one determination: a relation between
   unknowns with a stated 95 % uncertainty. Many determinations give the same unknown; this is the redundancy.
2. **One solution for all unknowns.** Weighted least squares over the whole network gives each value and the full
   covariance. Independent determinations that agree make the uncertainty smaller. Determinations that share a
   source do not.
3. **The worst offender.** After each solution, each determination has a normalised residual: its miss divided by
   its uncertainty. When a residual is too large, the uncertainty of the worst determination becomes larger, and
   the network gets a new solution. The loop stops when the network is consistent. The loop deletes nothing, and nobody
   averages by hand. The report lists each determination that lost weight.
4. **Provenance.** The report divides the variance of each value between the determinations. Thus the report
   shows which studies set each allowed range.

**The data that we have.** ReSpecTh v2.5 (`Prometheus/ReSpecTh/direct_xmls_v2.5`) has 443 files of direct k.
- 80 files are on reactions of our cores. Most other files are on C and N chemistry.
- 141 files are theory calculations. Only 9 of these are on our reactions, and none is in the temperatures of an
  active parameter.
- 24 of the 80 files give an "evaluated standard deviation" (relative) of the ELTE group. We must confirm its
  definition before we use it.
- The files have entry errors. In k00000018 (Sutherland 1986, H₂ + O), the 43 values at 504, 558, 643, 741 and 932 K
  are about e¹³ too high. The point at 1365 K is 10 times its neighbours.

The table gives the studies at 850–2700 K for the active parameters (comparison of 2026-12-18). Each study gives
one median of ln(k_study / k_published) at the nearest anchor.

| Rate | Studies near its anchors | Effect on the allowed range |
|---|---|---|
| H + O₂ ⇌ O + OH | 5 to 7 at each anchor | At 1437 K, the 7 medians are −0.06 to +0.15 about GRI-Mech 3.0. The allowed range is now −0.78 to +0.69. |
| H₂ + O ⇌ H + OH, H₂ + OH ⇌ H + H₂O | 3 to 4 at 1000 K | narrower |
| H + O₂ + M, k₀ in Ar and N₂ | 2 to 3 at each anchor; they disagree by up to 0.73 | the worst-offender loop decides |
| HO₂ + OH ⇌ H₂O + O₂ | 5 at 1000 K, with the ELTE deviation | narrower (Burke H2 row 83 now has a verified width of 1.43) |
| H + HO₂ (both channels), H + H₂O₂, HO₂ + O | none | no change without theory or more literature |
| H₂O₂ + M | 6 files at their own pressure (954–1461 K), no low-pressure limit | needs a fall-off determination (part 2) |

Thus the network helps most where the ranges are already narrow, and the widest ranges need theory.

We know one consequence now. The verified range of GRI-Mech 3.0 for H + O₂ ⇌ O + OH at 1437 K is +0.26 to +0.29.
This is outside the medians of all 7 studies. With a network range, the ignition group of GRI-Mech 3.0 can become
smaller. This shows the conflict between the two kinds of data. It does not hide it.

**The unknowns.** A rate is a key and a kind: ln k, ln k∞, or ln k₀ of one bath gas (ln k₀(Ar), ln k₀(N₂)). For
each rate, the unknowns are ln k at the three anchors. Near the anchors, ln k(T) is the mean published shape plus
one Arrhenius-form change through the anchors, as in step 4. Thus every value of a study is linear in the unknowns,
and the solution is exact without simulation.

A collider ratio ln(k₀(X)/k₀(Ar)) at 1437 K is the difference of two rates at that anchor.
- An anchor gets a network value only when the values of one used block or more go across it. At the other anchors,
  the rule of step 4 stays. The network does not extrapolate.
- The network uses only the values inside the window: the anchor span, widened by half an anchor step in 1/T on each
  side (868 to 4177 K). The form must hold only near the anchors.
- A weak term at the mean published value (standard deviation 50 in ln k) makes the solution exist when the blocks
  of a rate do not fix all three anchors. It moves a covered value by less than 0.01 standard deviations (check 2).

**The determinations.** Each is one linear relation, in the direction of the key, in cm, mol and s:

| Source | Relation |
|---|---|
| k of the key | ln k(T) = value |
| k in the reverse direction | ln k(T) − ln Kc(T) = value. Kc is the mean of the three cores (ATcT ΔfH in each), as step 4 does for the reverse rows of Nagy. |
| k₀ in the bath gas X | ln k₀(X)(T) = value |
| a theory value | one of the relations above, with the uncertainty of the method |

Part 2 adds three determinations: a ratio of channels, a sum of channels (total k), and k at the pressure of a
measurement. The last one comes from k₀, k∞ and F_cent. The last two determinations are not linear. The solution then repeats the linear solution
about the last point (Gauss-Newton). The 9 ReSpecTh files with k at their own pressure (H₂O₂ + M, H₂O + M) wait for
part 2.

**The rules for redundant data.**
1. **One source is one block, with all its values.** The values of one source (DOI) for one key, kind and bath gas
   are one block. Two ReSpecTh files of one paper are thus one block. The block covariance is
   C = diag(σ_point²) + s sᵀ, with s = u_sys / 2 for each value. The shared term s sᵀ limits the weight of the block.
   With more values, the information on the level of the block does not go past 1 / σ_sys². Thus 100 values of one
   study do not count as 100 independent values.

   The network uses all values of the block, at all their temperatures (your question, 2026-12-18). An earlier draft
   took the own fit of each study at three temperatures. That step was not necessary, because the covariance does
   the same job. It needs no extra fit and no choice of temperatures, and the network sees the full shape of each
   study.
2. **σ_point.** For an experiment, it is the scatter of the block about its own Arrhenius fit, or the reported ± of
   the value (taken as one standard deviation) when this is larger. It is never smaller than 0.02. A theory value
   has no scatter, thus its σ_point is 0.02, and its error is its systematic error.
3. **u_sys (95 %).** From, in this order: the input file, the ELTE "evaluated standard deviation" (× 2), the rule of
   the input file. The rules now: 0.262 (a factor of 1.3) for an experiment, and a barrier uncertainty of 1 kcal/mol
   for theory, which gives u_sys(T) = ΔE / (R T): 0.50 at 1000 K, 0.35 at 1437 K. The report names the source of
   u_sys of each block.
4. **An evaluation is not a determination.** Nagy (2015) and Baulch (2005) evaluate the same primary studies.
   Thus they do not go into the network, because their studies would count two times. The report gives the Nagy
   range next to the network range.
5. **A screen comes first.** A value that is more than ln 10 from all three mechanisms is a suspected entry error,
   and it stays out. The input file can turn the screen off for a study. It can also leave out single values with a
   note (leave_out_K), or a whole study (weight 0, as a blocked entry of ATcT).

**The worst-offender loop.**
1. Solve the network by weighted least squares with the covariance of each block.
2. Calculate the test value of each block: q = rᵀ C⁻¹ r / χ²₉₅(n), with r its residuals and n its number of values.
   q > 1 means that the block is outside its 95 % uncertainty.
3. When the largest q is more than 1, multiply the uncertainty of that block by 1.02, and go to 1. The step 1.02 is
   the step of ATcT itself. Its output for the adsorbate network is in ECC/Adsorbate_TN/output2.txt. There, 101
   adjustments gave factors of 3.7 and 2.4, and 632 adjustments gave a factor of 920 to two determinations. This is
   about 2 % for each adjustment.
4. When every q is 1 or less, stop.
A risk: when most studies of a rate share an error, the loop can take the weight from the correct study. Thus the
report gives the factor of each block, and we examine each block that lost weight. ATcT also relies on this review.

**The input.** Step 4 reads the ReSpecTh files in `data/respecth` (job key `respecth_folder`). This folder has copies of
the 80 files of ReSpecTh v2.5 whose reaction is a core key (its README.md and files.csv). `data/rate_network.yaml` is
the file that we write by hand:
- `rules`: the rules of u_sys (item 3);
- `respecth`: the changes to ReSpecTh studies, by file name (weight, leave_out_K, u_sys or barrier_kcal, screen,
  note);
- `studies`: the studies that ReSpecTh does not have, one entry for each source, key and kind, with the reaction as
  written, the units, the bath gas of a k₀, u_sys or barrier_kcal, and the points [T, k].
We add entries to this file when we find more literature and theory.

**The output to step 4.** The job key `parameters.rate_network` turns the network on; its default is false. With
false, parameters.csv is the same as before, byte for byte (test of 2026-12-18). With true, the allowed range at
each covered anchor is the network value ± `network_sigmas` standard deviations (default 2). Step 4 makes it wider
to contain every published value (your decision, 2026-12-18), and `low_from` and `high_from` are `network` or
`published`.

Steps 7 to 10 must then run again, because the allowed widths change the linear change of step 7.

The table gets the columns network_value, network_sigma, network_low and network_high. The folder results/network/
has these files:
- blocks.csv: each block with the source of its u_sys and its factor;
- values.csv: each anchor with its provenance;
- left_out_values.csv and skipped_files.csv;
- published_outside.csv: each published value outside its network range, in standard deviations.

**The codes and their checks.**

| Code | What it does | The check |
|---|---|---|
| `minimal/rate_studies.py` | Reads the ReSpecTh files and `data/rate_network.yaml`, converts each value to the key, the direction and the units, applies the screen and the window, and makes the blocks. | `checks/check_rate_network.py` 3 and 4: three files converted by hand agree within 1e-14 (k00000001, k00000003 in molecule units, and k00000023 in the reverse direction, with Kc from Cantera's forward and reverse rate constants). The screen leaves out the 43 values of k00000018 at 504, 558, 643, 741 and 932 K and the 6 entry errors of k00000023, and nothing else of these files. |
| `minimal/rate_network.py` | Solves the network, runs the worst-offender loop and calculates the provenance. | Check 1: in a test network with one wrong block (1.0 in ln k, u_sys 0.2), the loop gives the wrong block the largest factor (2.12; all others 1.00), and each covered value is within 1.60 standard deviations of the true value. Check 2: the weak term (above). |
| `minimal/parameter_space.py`, `minimal/main.py` (change) | Puts the network range into step 4 when `rate_network` is true. | Check 5: each allowed range contains the network range and the published values, and low_from and high_from are right. `checks/check_parameter_space.py` passes with the network on and off; it skips the rule tests at network anchors. |

**The first result (2026-12-18, ReSpecTh only, network on in a test copy of the results).**
- 71 ReSpecTh studies on core keys; 9 files skipped (k at their own pressure). 46 blocks with values on 11 rates.
  Values out: 290 outside the window, 50 by the screen, 1 by the input file.
- 621 adjustments of the worst offender. 17 blocks got a larger uncertainty. The largest factors: 30.7 (theory of
  HO₂ + OH, 10.1039/D0CP04120C), 6.7 (theory of HO₂ + HO₂, 10.1021/jp209684s), 5.5 (OH + OH, 2 values of 1973),
  3.0 (H₂ + O, 10.1016/0009-2614(95)00733-K).
- 18 anchors have a network value. The allowed width of the active parameters changes as follows:

| Rate, anchor | Allowed width before | Network ± 2σ | Allowed width after |
|---|---|---|---|
| H + O₂ ⇌ O + OH, 1000 / 1437 / 2554 K | 1.45 / 1.48 / 1.45 | 0.20 / 0.20 / 0.20 | 0.28 / 0.24 / 0.20 |
| H₂ + O ⇌ H + OH, 1000 K | 1.89 | 0.27 | 0.77 |
| H₂ + OH ⇌ H + H₂O, 1000 K | 1.40 | 0.22 | 0.22 |
| HO₂ + OH ⇌ H₂O + O₂, 1000 K | 2.39 | 0.46 | 1.14 |
| H + O₂ + M, k₀(Ar), 1437 K | 1.85 | 0.30 | 0.46 |
| H + O₂ + M, k₀(N₂)/k₀(Ar) | 1.40 | 0.59 | 0.59 |

- 23 published values are outside their network range. Examples: k₀(Ar) of H + O₂ + M at 1437 K in Burke H2 and
  Glarborg 2018 (3.8 σ below) and GRI-Mech 3.0 (2.3 σ above); H₂ + O at 1000 K in Burke H2 and Glarborg 2018 (9.3 σ
  below); HO₂ + HO₂ at 1437 K in Burke H2 and GRI-Mech 3.0 (13.6 σ above).
- The verified ranges of the ignition delays (cluster run of 40 rounds) are not all inside the new allowed ranges.
  H + O₂ ⇌ O + OH at 1437 K is outside in GRI-Mech 3.0 (27.237 to 27.264 against 26.884 to 27.126). It is also
  outside in Glarborg 2018, and at 2554 K in Burke H2 and Glarborg 2018. The N₂/Ar ratio is outside in Burke H2 and Glarborg 2018, and
  H₂ + OH at 1000 K is outside in Burke H2. Thus, with the network on, the groups of step 8 will change. This is
  the conflict between the direct studies and the ignition delays. The network shows it; it does not hide it.

**The decisions.**
1. Decided (2026-12-18): the published values stay inside the allowed range; the report shows each one that is
   outside its network range.
2. Decided (2026-12-18): a block has all its values (rule 1).
3. The level: ± 2σ now (job key `network_sigmas`). You can change it.
4. Open: the theory and the literature for the rates without direct data (H + HO₂ both channels, H + H₂O₂, HO₂ + O,
   H₂O₂ + M). This needs a literature search; the entries go into `data/rate_network.yaml`.
5. Open: when to run steps 7 to 10 with the network on.

## What we leave out at the start

- the joint fit (step 8c finds only the shared group, and each mechanism keeps its own point), the uncertainty
  scenarios and the laboratory offsets;
- the reactions outside the measurement core;
- the rapid-compression-machine points;
- the thermochemistry as parameters: ΔfH is from ATcT, S and Cp are from each mechanism.

## Later, when the first result is correct

1. Evaluated uncertainties for the rates that Nagy (2015) does not give, and above 2500 K. The rate network
   ("The allowed range from direct and theory k", design 2026-12-18) gives them from the direct and theory studies.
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
| The shared group (step 8c), the region loop (steps 9 and 10) and the ranges of the shared group | not known | the hand-worked example and the laptop test measure it |

Each step runs first as a short test on the laptop. The test uses the same code on a smaller problem: a larger
active limit (step 8: 5 measurement uncertainties) gives fewer active parameters. You accept each step from its
test. Then one Slurm job runs the full workflow on the cluster.

## Scale: larger fuels

The cost of one piece of the region (steps 8b, 9 and 10) is about 3 × T(k) × N × t:
- T(k) = (k + 1)(k + 2) / 2 is the number of terms of a full quadratic in k parameters;
- k is the largest number of active parameters of one measurement;
- N is the number of measurements, because each sample simulates every measurement;
- t is the time of one simulation.

The laptop test of step 10 shows this cost. For Glarborg, k = 13 and N = 650, thus one piece needs 315 samples and
204 750 simulations. On 8 processes, one piece took about 55 minutes (t = 0.13 s). In the first face test, 64 of
132 faces failed. The step then sampled 9 new pieces in 11.6 h.

The full H2 problem has k = 44 to 46. Thus one piece needs about 2.1 × 10⁶ simulations (see the table above).

For larger fuels, k, N, t and the number of pieces all increase. One measurement with a large k sets the number of
samples for all measurements. An example, not a measurement: k = 40, N = 3000 and t = 1 s give about 2000 CPU hours
for one piece. Thus the present method does not scale. These changes make it scale; the method changes come last:

1. Each measurement gets only the samples that its own quadratic needs, 3 × T(k_i). The cost becomes the sum of
   3 × T(k_i) × t_i over the measurements. The method does not change.
2. One store keeps each simulation, with its mechanism, point and measurement. A larger piece, or a half of a
   piece, uses the samples that are already inside it. Steps 9 and 10 simulate only the measurements of the group.
   The method does not change.
3. The simulations run as independent jobs on the cluster (a Slurm job array). The step codes make the list of
   jobs and read the results. A stopped run loses no simulation.
4. A smaller surrogate: a quadratic in the stiff directions of the region, and linear terms in the sloppy
   directions. The number of terms falls from about k²/2 to about s²/2 + k, with s the number of stiff directions.
   This changes the method. Its check: the held-back error stays below the split limit of step 9.
5. Step 7 gets the sensitivity of each delay to all rates from one simulation (the sensitivity analysis of
   Cantera). At present, it uses two simulations for each parameter. Its check: the result agrees with the central
   differences of step 7 for H2. We do not know yet if it is correct for the OH* signal.

A measurement on one larger fuel decides which changes are necessary. It gives:
- t for one simulation with a large mechanism;
- the spread of k_i after step 7, on a part of the data.

If most k_i are small, changes 1 to 3 are enough. If most k_i are large, change 4 is necessary too. Changes 1 and 2
come before the full H2 run in all cases.

Changes 1 and 2 are in steps 9 and 10 (verified_ranges.build_piece). Each measurement of the group keeps all
held-back samples, thus the held-back error has the same strength as before. In the laptop test of Glarborg, one
piece then needs about 63 000 simulations in place of 204 750. A half of a piece takes about one half of its samples
from the piece. A piece that is 1.5 times wider in 9 directions takes only about 4 % of its samples. Step 8b still
simulates every measurement at every sample.

Hit-and-run gives correlated points. Two chains of one piece differ by the Kolmogorov-Smirnov test (p down to 1e-11
in 14 dimensions). Thus a held-back chain is not a fully independent sample. This is an open item for step 8b.
