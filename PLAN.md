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
   rates that fit in m. The range of each rate constant in m is its lowest and its highest value in this set.

   The surrogates cover the region near the data (step 8a). We use a surrogate only inside its region. If a range
   end is on a face of the region inside the allowed box, the region becomes larger in that direction. Then step
   8b samples the larger region again. If one quadratic then misses by more than 0.1 of the uncertainty, we cut the
   region into pieces with their own quadratics. Thus the region does not set a range.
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

## What we leave out at the start

- the joint fit (step 8c finds only the shared group, and each mechanism keeps its own point), the uncertainty
  scenarios and the laboratory offsets;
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
