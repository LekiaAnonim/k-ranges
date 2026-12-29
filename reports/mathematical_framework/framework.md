---
title: "Rate-constant ranges from ignition-delay measurements"
subtitle: "A mathematical framework and workflow"
date: "26 December 2026"
---

# The question

A kinetic model predicts an ignition delay from its rate constants and its thermochemistry. Different published models
use different rate constants for the same reaction. Each model fits some of the measured delays and misses others.

This document answers one question. Which values of the important rate constants let one model fit the largest
possible set of measurements together, within the uncertainty of each measurement, while every rate constant obeys the
physical laws?

The answer for each rate constant is a range. The lowest value in the range and the highest value in the range are
values at which the model still fits every measurement of that set and obeys the laws. The workflow has seven parts.

1. Compare each prediction with its measurement, and decide whether it fits.
2. Choose the uncertain parameters, and set an allowed range for each of them.
3. Find the temperatures that the simulations use, and write the physical laws on the rate constants for all of these
   temperatures. Cut the allowed ranges to the laws, and move the published point to the nearest point that obeys the
   laws.
4. Keep only the parameters that can move a prediction by much more than its uncertainty.
5. Find the largest group of measurements that fit at one set of parameter values.
6. From that set of values, walk to the lowest and to the highest value of each parameter at which the group still
   fits and the laws hold.
7. Check each end point again by direct simulation, and report the verified range.

Each section below gives the equations of one part. The section "The range problem" states in one place what the workflow
computes and under which conditions. Appendix A lists the symbols. Appendix B gives the file and the function that do
each part, and Appendix C gives the settings.

# Measurements, predictions and the fit test

## The measured value and its uncertainty

Each measurement $i$ ($i = 1, \dots, n$) is one ignition delay $\tau_i^{\operatorname{meas}}$ at a given temperature,
pressure and mixture. The data file gives its relative standard deviation $\sigma_i$. The framework works with
logarithms of the delays, because the delays cover several orders of magnitude and their errors are relative.

$$y_i = \ln \tau_i^{\operatorname{meas}} \qquad (1)$$

$$u_i = \ln\left(1 + 2\sigma_i\right) \qquad (2)$$

The quantity $u_i$ is the measurement uncertainty at two standard deviations, on the logarithmic scale. A delay of
1 ms with $\sigma_i = 0.10$ gives $u_i = \ln 1.2 = 0.182$.

## The predictions of the models

Model (mechanism) $m$ ($m = 1, \dots, M$) gives the predicted delay $\tau_{i,m}^{\operatorname{sim}}$ of measurement $i$ by a
Cantera simulation at the conditions of that measurement. All predictions form one matrix with one row for each
measurement and one column for each model.

$$Y_{i,m} = \ln \tau_{i,m}^{\operatorname{sim}}, \qquad
\mathbf{Y} = \begin{bmatrix} Y_{1,1} & Y_{1,2} & \cdots & Y_{1,M} \\
Y_{2,1} & Y_{2,2} & \cdots & Y_{2,M} \\
\vdots & \vdots & \ddots & \vdots \\
Y_{n,1} & Y_{n,2} & \cdots & Y_{n,M} \end{bmatrix} \qquad (3)$$

## The miss and the fit test

The miss of measurement $i$ in model $m$ is the difference between the logarithm of the prediction and the logarithm
of the measurement.

$$\operatorname{miss}_{i,m} = Y_{i,m} - y_i = \ln\frac{\tau_{i,m}^{\operatorname{sim}}}{\tau_i^{\operatorname{meas}}} \qquad (4)$$

Measurement $i$ fits in model $m$ when the miss is not larger than the uncertainty.

$$\left|\operatorname{miss}_{i,m}\right| \le u_i
\quad\Longleftrightarrow\quad
\frac{\left|\operatorname{miss}_{i,m}\right|}{u_i} \le 1 \qquad (5)$$

When the ratio in Eq. (5) is more than 1, the measurement misses. In delays, Eq. (5) means
$\tau_i^{\operatorname{meas}}/(1 + 2\sigma_i) \le \tau_{i,m}^{\operatorname{sim}} \le \tau_i^{\operatorname{meas}}(1 + 2\sigma_i)$.
A simulation that fails gives no delay. Such a measurement does not fit.

# The uncertain parameters

## What a prediction depends on

A prediction depends on the thermochemistry and on the kinetics of the model.

$$Y_{i,m} = f_m\left(C_p(T),\, S(T),\, H(T),\, k(T, P, X)\right) \qquad (6)$$

In this problem, the rate constants are the uncertain parameters. The thermochemistry is not a parameter. Before any
simulation, the enthalpy of formation at 298.15 K of each reactive species becomes the Active Thermochemical Tables
(ATcT) value, in every model. Only the enthalpy moves; $S$ and $C_p$ do not change. Thus all models share one
thermochemistry, and the reverse rate constants follow from the forward rate constants and the ATcT equilibrium
constants. A difference between two models then comes from their rate constants only.

## The parameters at the anchor temperatures

A rate constant is a function of temperature, not one number. The framework therefore gives each rate constant a
value at a small number of anchor temperatures $T_1 < T_2 < T_3$. The anchors are at equal steps in $1/T$ between the
lowest and the highest initial temperature of the measurements.

Each parameter $p_j$ ($j = 1, \dots, N$) is one number of one reaction in one of five kinds.

| Kind | The parameter |
|---|---|
| $\ln k$ | the rate constant of a reaction without a third body, at one anchor |
| $\ln k_0^{R}$ | the low-pressure limit with the reference collider $R$, at one anchor |
| $\ln k_\infty$ | the high-pressure limit of a fall-off reaction, at one anchor |
| $F_{\operatorname{cent}}$ | the centre of the Troe fall-off shape, at one anchor |
| $\ln\left(k_0^{X}/k_0^{R}\right)$ | the ratio for another collider $X$, one value at the middle anchor |

The reference collider $R$ is the diluent with the largest summed mole fraction over all measurements. Each rate
constant is in the direction of its reaction key, in cm, mol and s.

## The rate constant between the anchors

At a set of parameter values, each model keeps the shape of its own rate constant. The change from the published
value is one Arrhenius-form function of temperature.

$$\ln k_m(T;\mathbf{p}) = \ln k_m^{0}(T) + \Delta\alpha + \Delta n \ln T - \frac{\Delta\varepsilon}{T} \qquad (7)$$

The three numbers $\Delta\alpha$, $\Delta n$ and $\Delta\varepsilon$ are the solution of three linear equations. The
change must equal the parameter change at each anchor.

$$\begin{bmatrix} 1 & \ln T_1 & -1/T_1 \\ 1 & \ln T_2 & -1/T_2 \\ 1 & \ln T_3 & -1/T_3 \end{bmatrix}
\begin{bmatrix} \Delta\alpha \\ \Delta n \\ \Delta\varepsilon \end{bmatrix}
= \begin{bmatrix} p_1 - p_1^{0} \\ p_2 - p_2^{0} \\ p_3 - p_3^{0} \end{bmatrix} \qquad (8)$$

Here $p_a$ is the parameter of this rate constant at anchor $T_a$, and $p_a^{0}$ is its published value. In Cantera,
the change multiplies $A$ by $e^{\Delta\alpha}$, adds $\Delta n$ to $n$ and adds $R\,\Delta\varepsilon$ to $E_a$.
Thus $\ln k$ is exactly linear in the parameters at every temperature. At an anchor $T_a$, $\ln k$ equals $p_a$
exactly.

## The published point

The published values of model $m$ form its published point.

$$\mathbf{p}_m^{0} = \left(p_{1,m}^{0},\, p_{2,m}^{0},\, \dots,\, p_{N,m}^{0}\right) \qquad (9)$$

Each model has its own published point. The same parameter has a different published value in different models. A
reaction that one model does not have gives no value for that model.

## The allowed range and the allowed box

The allowed range of a parameter is the same in every model. Its basis is the spread of the published values. For a
parameter in logarithmic form, the range goes from the lowest published value divided by a factor $f$ to the highest
published value times $f$.

$$p_j^{-} = \min_m p_{j,m}^{0} - \ln f, \qquad p_j^{+} = \max_m p_{j,m}^{0} + \ln f, \qquad f = 2 \qquad (10)$$

The rule has three additions.

- For $F_{\operatorname{cent}}$, the range is the lowest published value minus 0.2 to the highest published value plus 0.2.
  It stays inside 0.05 to 1.0.
- Nagy et al. (2015) evaluated some rate constants. Where their evaluation covers an anchor, the allowed range is the
  union of Eq. (10) and their range, $\ln k_{\operatorname{mean}} \pm f_{\mathrm{N}}(T)\ln 10$. Thus no allowed range is
  narrower than an evaluated range.
- When the rate network of the direct and theory studies is in use, it gives a value $\hat{x}_j$ and a standard
  deviation $\hat{s}_j$ at each anchor that it covers. The allowed range there becomes
  $\hat{x}_j \pm 2\hat{s}_j$. It then widens so that every published value is inside it.

Eq. (10) is our rule. It is not an evaluated uncertainty. The physical laws can then cut an allowed range (Eq. 20).

All allowed ranges together make the allowed box $\mathcal{B}$. The width of the range of parameter $j$ is $w_j$.

$$\mathcal{B} = \left\{\mathbf{p} : p_j^{-} \le p_j \le p_j^{+},\ j = 1, \dots, N\right\},
\qquad w_j = p_j^{+} - p_j^{-} \qquad (11)$$

![Figure 1. The allowed box of two parameters. The squares are the published points of three models. The shaded set F holds
the points where every measurement of the group fits. F is not convex. The star is the start point, and the circles
are the lowest and the highest point of F along each parameter. The verified range of $p_1$ goes from the low corner
of $p_1$ to its high corner. The figure is a schematic, and its shapes are not data.](figures/allowed_box_and_feasible_set.png){width=6.3in}

# The temperature range and the physical laws

## The temperatures that the simulations use

A simulation starts at the initial temperature of its measurement. The reactions then heat the gas. Each simulation is
adiabatic and at constant volume, so the temperature rises toward the temperature of the equilibrium state at the same
internal energy and volume. Thus a simulation uses the rate constants at every temperature between the initial
temperature and the equilibrium temperature of its measurement. All simulations together use the temperature range

$$\left[T_{\operatorname{lo}},\ T_{\operatorname{hi}}\right], \qquad
T_{\operatorname{lo}} = \min_i T_i^{\operatorname{init}}, \qquad
T_{\operatorname{hi}} = \max_i T_i^{\operatorname{eq}} \qquad (12)$$

The code calculates both limits from the measurements and the ATcT thermochemistry of each model, and takes the
maximum over the models. For the 650 hydrogen measurements, $T_{\operatorname{lo}} = 1000$ K and
$T_{\operatorname{hi}} = 3065$ K (Burke; 3062 K in Glarborg and in GRI-Mech 3.0). The highest initial temperature is
2554 K, but 68 measurements reach a higher equilibrium temperature, and 31 of them reach more than 3000 K.

The results of the framework apply on this range only. No simulation uses a rate constant below
$T_{\operatorname{lo}}$, so the measurements give no information there. Eq. (7) still gives a value of $\ln k$ below
$T_{\operatorname{lo}}$, but the framework does not report it and does not use it.

## The rate constant as a linear function of the parameters

By Eqs. (7) and (8), the logarithm of each rate term $q$ (one rate constant in one direction) is a linear function of
the parameters at each temperature.

$$\ln k_q(T;\mathbf{p}) = \ln k_q^{0}(T) + \mathbf{a}_q(T)\cdot\left(\mathbf{p} - \mathbf{p}^{0}\right) \qquad (13)$$

The vector $\mathbf{a}_q(T)$ holds the weights $[1,\ \ln T,\ -1/T]$ times the inverse of the matrix of Eq. (8), at
the anchors of rate term $q$, and zero for all other parameters. A collider ratio adds 1 for its own parameter.

## The laws

Each law must hold at every temperature of $[T_{\operatorname{lo}}, T_{\operatorname{hi}}]$.

**The collision limit.** A bimolecular rate constant is not larger than the rate constant of collisions of its two
reactants.

$$\ln k_q(T;\mathbf{p}) \le \ln Z_q(T) \quad \text{for all } T \in \left[T_{\operatorname{lo}}, T_{\operatorname{hi}}\right] \qquad (14)$$

The collision rate constant comes from the Lennard-Jones model of the collision.

$$Z_q(T) = N_A\,\pi\sigma_{AB}^2\sqrt{\frac{8k_BT}{\pi\mu_{AB}}}\;\Omega^{(2,2)*}\!\left(\frac{k_BT}{\epsilon_{AB}}\right),
\qquad \sigma_{AB} = \frac{\sigma_A + \sigma_B}{2}, \qquad \epsilon_{AB} = \sqrt{\epsilon_A\epsilon_B} \qquad (15)$$

The law applies in each direction in which the rate term is bimolecular. These are $k$ and $k_\infty$ of $A + B$, and
$k_0^{X}$ of a dissociation $AB + X$. A termolecular $k_0$, a unimolecular $k_\infty$ and $F_{\operatorname{cent}}$
have no collision limit.

**The floor of the temperature exponent.** The local temperature exponent of a rate constant is not smaller than a
lowest value $n_{\min}$.

$$\frac{d\ln k_q}{d\ln T}(T;\mathbf{p}) = \frac{d\ln k_q^{0}}{d\ln T}(T) + \Delta n_q + \frac{\Delta\varepsilon_q}{T}
\ \ge\ n_{\min} \quad \text{for all } T \in \left[T_{\operatorname{lo}}, T_{\operatorname{hi}}\right] \qquad (16)$$

In terms of the apparent activation energy, $E_a(T) = RT\,d\ln k/d\ln T$, Eq. (16) is $E_a(T) \ge n_{\min}RT$. The
numbers $\Delta n_q$ and $\Delta\varepsilon_q$ are linear in $\mathbf{p}$ by Eq. (8), thus Eq. (16) is linear in
$\mathbf{p}$. The value $n_{\min} = -1$ is a judgement, not a law. A reaction with a barrier has $n_{\min} \ge 0$, and a
reaction without a barrier can have a weak negative temperature dependence. The value $-1$ passes every published
rate constant of the three hydrogen models. The floor applies to rate terms of the kind $\ln k$, in both directions.
The program calculates $d\ln k_q^{0}/d\ln T$ exactly from the Arrhenius terms $k_i = A_i T^{b_i}\exp(-E_i/RT)$ of the
mechanism. For a sum of terms, the exponent is $\sum_i k_i\,(b_i + E_i/RT) / \sum_i k_i$. For a rate in the reverse
direction, the program subtracts $d\ln K_c/d\ln T = \Delta H^\circ/RT - \Delta\nu$ (van 't Hoff, with $K_c$ in
concentration units).

**Detailed balance.** The reverse rate constant follows from the forward rate constant and the ATcT equilibrium
constant $K_c$, which does not depend on $\mathbf{p}$.

$$\ln k_q^{\operatorname{rev}}(T;\mathbf{p}) = \ln k_q(T;\mathbf{p}) - \ln K_c(T) \qquad (17)$$

Thus a law on a reverse rate constant is also linear in the forward parameters. Rules from experts can add bounds on
$k$ at given temperatures, or on an apparent activation energy between two temperatures.

## The rows of the laws

Eqs. (14) and (16) are conditions at every temperature of a range. This is a semi-infinite set of linear conditions.
The code writes each condition at the temperatures of a grid with the step $\Delta T = 10$ K.

$$\mathbf{G}\mathbf{p} \le \mathbf{g}, \qquad
T \in \left\{T_{\operatorname{lo}},\ T_{\operatorname{lo}} + \Delta T,\ \dots,\ T_{\operatorname{hi}}\right\} \qquad (18)$$

A point that keeps the rows of Eq. (18) can still break a law between two temperatures of the grid. For example, the
base point of GRI-Mech 3.0 on the 10 K grid put the rate constant of H~2~O~2~ + OH on the collision limit at 2600 K
and at 2610 K. Between these temperatures, the rate constant was above the limit by $4.7 \times 10^{-7}$ in $\ln k$,
with the peak at 2600.85 K.

The code removes such breaks with the exchange method of semi-infinite programming (Hettich and Kortanek, SIAM Review
35 (1993) 380-429). When a step finds a point, the code searches the point for the largest excess of each law over the
whole range:

1. It calculates the excess of each law on a grid with the step 1 K.
2. At each local maximum of the excess on this grid, it fits a parabola through the excess at the maximum and at
   the two neighbouring temperatures. The vertex of the parabola gives the temperature of the peak.
3. It calculates each law exactly at the temperature of each peak.

When a law breaks by more than $10^{-9}$, the code adds the temperature of the largest excess to the grid of Eq. (18)
for that mechanism. From then on, every law of the mechanism also holds at this temperature, and the step finds its
point again. The loop stops when the search finds no break. The base point, the start point of the group and the
corners of the walks use this loop.

In the example above, one added temperature (2600.85 K) removed the break of the base point. The base values changed
by less than $5 \times 10^{-7}$. A check of every law on a 0.05 K grid over the whole range found the same largest
excess as the search before the loop, and no excess after it.

The search needs only the value of each law at a given temperature. Thus it works for every form of rate constant and
for every new law without new mathematics. The proven range does not need the loop. It is an outer bound of the points
that keep the rows, and fewer rows give a larger set. Thus the bound also holds for the points that keep the laws at
every temperature.

A step $\mathbf{s}$ from a point $\mathbf{p}$ must keep the rows. For a row that fails at $\mathbf{p}$, the step must
not make it fail by more.

$$\mathbf{G}\mathbf{s} \le \max\left(\mathbf{g} - \mathbf{G}\mathbf{p},\ \mathbf{0}\right) \qquad (19)$$

The rows of Eq. (19) are hard constraints in the mixed-integer program and in both linear programs. They are exact,
thus they need no margin and no test by simulation.

## The allowed box within the laws

At an anchor $T_a$, $\ln k$ equals the parameter $p_a$ (Eq. 8). Thus the collision limit at the anchor is a limit on
the parameter itself. The high limit of the allowed range becomes

$$p_j^{+} \leftarrow \min\left(p_j^{+},\ \ln Z_q(T_a),\ \ln Z_q^{\operatorname{rev}}(T_a) + \ln K_c(T_a)\right) \qquad (20)$$

for each bimolecular rate term $q$ with its anchor parameter $j$ at $T_a$. The second value is for the forward
direction, and the third value is for the reverse direction (Eq. 17). A direction that is not bimolecular gives no
value. Thus no point of the allowed box breaks the collision limit at an anchor. A published value above the collision
limit is then outside the allowed box.

## The base point

The published point of a model can break a law. For example, the rate constant of OH + H~2~O~2~ $\rightarrow$
H~2~O + HO~2~ in GRI-Mech 3.0 is larger than the collision rate constant above 1670 K, and 18 times larger at
2554 K. The framework therefore moves the published point to the nearest point of the box that obeys every law. This
point is the base point $\mathbf{p}^{b}$. It is the solution of one linear program over all $N$ parameters.

$$\mathbf{p}^{b} = \arg\min_{\mathbf{p}} \ \sum_{j=1}^{N} \frac{\left|p_j - p_j^{0}\right|}{w_j}
\quad \text{subject to} \quad \mathbf{p} \in \mathcal{B},\ \ \mathbf{G}\mathbf{p} \le \mathbf{g} \qquad (21)$$

The absolute values become linear with one more variable for each parameter. When the published point obeys every
law, $\mathbf{p}^{b} = \mathbf{p}^{0}$. When the program has no solution, no point of the box obeys the laws, and the
run stops with a report. The run reports each parameter that moved, with its published value and its base value.

For the hydrogen run, the published points of Burke and Glarborg obey every law, so their base points are their
published points. In GRI-Mech 3.0, three parameters move. The rate constant of OH + H~2~O~2~ moves down by 0.54 in
$\ln k$ at 1437 K and by 2.91 at 2554 K. The rate constant of HO~2~ + OH $\rightarrow$ H~2~O + O~2~ moves down by
0.008 at 2554 K, because it is above the collision limit from 3049 K to $T_{\operatorname{hi}}$, by at most 1.3 %.

# The active parameters

Most parameters change no prediction by a visible amount. The framework keeps only the parameters that can move a
prediction by much more than its uncertainty.

The sensitivity of the prediction of measurement $i$ to parameter $j$ comes from central differences at the base
point. The step is $h_j = 0.05$ for a parameter in logarithmic form and $h_j = 0.02$ for $F_{\operatorname{cent}}$.

$$S_{ij} = \frac{\partial \ln \tau_i^{\operatorname{sim}}}{\partial p_j}
\approx \frac{\ln \tau_i^{\operatorname{sim}}\!\left(\mathbf{p}^{b} + h_j \mathbf{e}_j\right)
- \ln \tau_i^{\operatorname{sim}}\!\left(\mathbf{p}^{b} - h_j \mathbf{e}_j\right)}{2 h_j} \qquad (22)$$

Here $\mathbf{e}_j$ is the unit vector of parameter $j$. When $p_j$ is $\ln k$, $S_{ij}$ is the usual logarithmic
sensitivity $\partial \ln \tau / \partial \ln k$.

The linear change $c_{ij}$ is the change of prediction $i$, in units of its uncertainty, when parameter $j$ alone goes
from one end of its allowed range to the other. The allowed range is the range after Eq. (20).

$$c_{ij} = \frac{S_{ij}\, w_j}{u_i} \qquad (23)$$

Parameter $j$ is active when $\max_i |c_{ij}| > 3$. Thus an active parameter can move at least one prediction by more
than three measurement uncertainties. All other parameters are fixed at their base values. From here on,
$\mathbf{p}$ holds only the active parameters of one model, and each model has its own problem.

# The range problem

This section states what the workflow computes. For one model, the active parameters are $\mathbf{p}$, and the fixed
parameters stay at their base values $\mathbf{p}_{\operatorname{fix}}^{b}$. The group $\mathcal{G}$ is the set of
measurements of the next section. The feasible set holds the points of the allowed box at which every measurement of
the group fits and every law holds.

$$F = \left\{\mathbf{p} \in \mathcal{B} :\
\left|\operatorname{miss}_i\!\left(\mathbf{p},\ \mathbf{p}_{\operatorname{fix}}^{b}\right)\right| \le u_i
\ \text{ for every } i \in \mathcal{G},\ \
\mathbf{G}\mathbf{p} \le \mathbf{g}\right\} \qquad (24)$$

The rows $\mathbf{G}\mathbf{p} \le \mathbf{g}$ include the laws at every temperature of
$[T_{\operatorname{lo}}, T_{\operatorname{hi}}]$ (Eq. 18), and the fixed parameters enter them at their base values.
The range of active parameter $k$ is the interval of its values over $F$.

$$\left[\ \min_{\mathbf{p} \in F} p_k,\ \ \max_{\mathbf{p} \in F} p_k\ \right] \qquad (25)$$

Eqs. (24) and (25) contain three conditions. Each result of the framework holds only under them.

- **The fixed parameters are at their base values.** The range is conditional on them. A fixed parameter can move a
  prediction by up to three uncertainties by itself (Eq. 23), and all fixed parameters together can move it by more.
  The joint shift $d_i$ is the largest change of prediction $i$, in units of $u_i$, when every fixed parameter moves
  across its allowed range in the direction that adds to the change.

  $$d_i = \sum_{j\ \operatorname{fixed}} \left|c_{ij}\right| \qquad (26)$$

  The run reports the largest $d_i$ over the group and the number of measurements of the group with $d_i > 1$. In the
  physical run of 24 to 26 December 2026, the largest $d_i$ was 10.2 to 10.9 in the three models, and more than half of the
  measurements of each group had $d_i > 1$. Eq. (26) is a worst case of the linear model. A smaller active limit does
  not remove this condition. With a limit of 1, the largest $d_i$ was still 4.2 to 5.4.
- **The group is fixed.** The range belongs to the group $\mathcal{G}$. A different group gives a different $F$ and a
  different range. Thus a comparison of two runs, or of two models, must state the group of each side.
- **The temperature range is fixed.** The laws hold on $[T_{\operatorname{lo}}, T_{\operatorname{hi}}]$, and the
  range says nothing about the rate constant outside it.

# The largest group of measurements

## The problem

No point of the allowed box fits every measurement. The measurements disagree with each other within the model, or
the model has a fault that the parameters cannot fix. The first problem is therefore to find the largest group of
measurements that fit at one point of the box. In optimisation, this is a maximum feasible subsystem of the
conditions in Eq. (5).

## The linear model of the misses

Near a point $\mathbf{p}$, the miss of each measurement changes in proportion to the step $\mathbf{s}$.

$$\operatorname{miss}_i(\mathbf{p} + \mathbf{s}) \approx \operatorname{miss}_i(\mathbf{p}) + \sum_{j} S_{ij}\, s_j
= \operatorname{miss}_i + \mathbf{S}_i \mathbf{s} \qquad (27)$$

In this part, the slopes come from forward differences at the current point,
$S_{ij} = \left[\operatorname{miss}_i(\mathbf{p} + h_j\mathbf{e}_j) - \operatorname{miss}_i(\mathbf{p})\right]/h_j$. With
Eq. (27), measurement $i$ fits after the step when the step satisfies two linear conditions.

$$-u_i - \operatorname{miss}_i \le \mathbf{S}_i \mathbf{s} \le u_i - \operatorname{miss}_i \qquad (28)$$

## The mixed-integer linear program

A switch $z_i \in \{0, 1\}$ marks each measurement. With $z_i = 1$, measurement $i$ must fit. With $z_i = 0$, its
conditions are switched off. The program finds the step that switches on the most measurements.

$$\max_{\mathbf{s},\,\mathbf{z}} \ \sum_{i=1}^{n} z_i \qquad (29)$$

The program has these constraints, and the rows of the laws (Eq. 19).

$$\operatorname{miss}_i + \mathbf{S}_i \mathbf{s} \le u_i + \beta_i (1 - z_i) \qquad (30)$$

$$-\left(\operatorname{miss}_i + \mathbf{S}_i \mathbf{s}\right) \le u_i + \beta_i (1 - z_i) \qquad (31)$$

$$s_j^{\operatorname{lo}} \le s_j \le s_j^{\operatorname{hi}}, \qquad
s_j^{\operatorname{lo}} = \max\left(p_j^{-} - p_j,\, -\rho\right), \qquad
s_j^{\operatorname{hi}} = \min\left(p_j^{+} - p_j,\, \rho\right) \qquad (32)$$

$$z_i \in \{0, 1\}, \qquad z_i = 0 \text{ when measurement } i \text{ has no simulation} \qquad (33)$$

Eq. (32) keeps the step in the allowed box and in a trust square of half-width $\rho$. The constant $\beta_i$
switches the conditions of measurement $i$ off when $z_i = 0$.

$$\beta_i = \max\left(0,\ \left|\operatorname{miss}_i\right| + \sum_j \left|S_{ij}\right|
\max\left(\left|s_j^{\operatorname{lo}}\right|, \left|s_j^{\operatorname{hi}}\right|\right) - u_i\right) \qquad (34)$$

The sum in Eq. (34) is the largest value that $|\mathbf{S}_i\mathbf{s}|$ can have in the square. Thus
$|\operatorname{miss}_i + \mathbf{S}_i\mathbf{s}| \le u_i + \beta_i$ holds at every step in the square, and $z_i = 0$
removes no step. A smaller $\beta_i$ makes the linear relaxation of the program tighter, and the solver is then
faster. Eq. (34) is a valid value, but it is not always the smallest valid value. The square need not be symmetric
about the point, and the signs of the $S_{ij}$ can partly cancel.

The handwritten form of the program uses an excess $e_i \ge 0$ in place of $\beta_i(1 - z_i)$. The conditions are
$|\operatorname{miss}_i + \mathbf{S}_i\mathbf{s}| \le u_i(1 + e_i)$ and $u_i e_i \le \beta_i (1 - z_i)$, and the objective
is $\sum_i z_i - w\sum_i e_i$. With a small weight $w$, both forms give the same group.

## The search

The program uses the linear model, so a direct simulation must check its step. The search repeats one round.

1. Simulate every measurement at $\mathbf{p}$. Calculate the slopes by forward differences.
2. Solve Eqs. (29) to (33) for the step $\mathbf{s}$.
3. Simulate every measurement at $\mathbf{p} + \mathbf{s}$, and count the measurements that fit.
4. If more measurements fit than at $\mathbf{p}$, move to $\mathbf{p} + \mathbf{s}$. If not, halve $\rho$ and solve
   the program again with the same slopes.

The search starts at the base point with $\rho = 0.3$ (in parameter units). It stops when every measurement fits or
when $\rho < 0.01$. The group $\mathcal{G}$ is the set of measurements that fit at the last point. This point is the
start point $\mathbf{p}^{s}$. The base point obeys the laws, and each step keeps the rows of Eq. (19), so the start
point also obeys the laws.

In the run without the rate network and the priors, the group of GRI-Mech 3.0 had 429 of 650 shock-tube
measurements, with 17 active parameters. The group of Burke H2 had 434 measurements (21 active parameters), and the
group of Glarborg 2018 had 431 (19 active parameters).

The search is local. Each program is exact for the linear model, but the search keeps only steps that improve the
count. Thus the group is a large group that fits, and nothing proves that no larger group exists.

# The feasible set and its corners

The feasible set $F$ is the set of Eq. (24). For each active parameter $k$, $F$ has a low corner and a high corner.
They are the solutions of two optimisation problems.

$$\mathbf{p}^{k,\operatorname{low}} = \arg\min_{\mathbf{p} \in F} p_k, \qquad
\mathbf{p}^{k,\operatorname{high}} = \arg\max_{\mathbf{p} \in F} p_k \qquad (35)$$

The true range of $p_k$ is Eq. (25). No formula gives it, for four reasons.

- Each value of $\operatorname{miss}_i(\mathbf{p})$ costs one Cantera simulation.
- The constraints of the measurements are not linear in $\mathbf{p}$.
- $F$ is not convex. It can have a narrow part, as in Fig. 1, and a straight line between two of its points can leave
  it.
- Thus a local method can stop at a local end.

The framework therefore solves each problem of Eq. (35) step by step, with a walk. Each walk starts at
$\mathbf{p}^{s}$, which is in $F$.

# One round of the walk

Fig. 2 shows one round of a walk to the low corner of $p_1$. A walk to a high corner is the same with the opposite
sign.

![Figure 2. One round of the walk to the low corner of $p_1$. The linear program moves from p to the top-left corner of the
trust square. It stays inside the linear edge of measurement A, which the slopes at p give. The true edge of A bends,
so A misses at p + s. Bisection on the line from p to p + s finds the last point that fits, and the walk moves there.
The figure is a schematic, and its shapes are not data.](figures/one_walk_round.png){width=6.3in}

## Linearise

At the current point $\mathbf{p}$, direct simulation gives the misses of the group. Central differences give the
slopes.

$$S_{ij} = \frac{\operatorname{miss}_i(\mathbf{p} + h_j\mathbf{e}_j) - \operatorname{miss}_i(\mathbf{p} - h_j\mathbf{e}_j)}{2h_j}
\qquad (36)$$

The error of a forward difference is about the curvature times $h_j$. The error of a central difference is about the
third derivative times $h_j^2$. Thus the linear model of Eq. (27) is more accurate with Eq. (36), and direct simulation
rejects fewer steps.

## The band, the margin and the excess

The linear model puts measurements exactly on the edge of their uncertainty. The curvature of $\ln\tau$ then puts
some of them just outside. The band of each measurement is therefore smaller than $u_i$ by a margin.

$$b_i = u_i - \mu_i, \qquad
\mu_i = \max\left(\kappa_i\, r^2,\ \eta\, u_i\, \frac{r}{r_0}\right) \qquad (37)$$

Here $r$ is the radius of the trust square as a fraction of each allowed width. The first radius is $r_0 = 0.05$, and
$\eta = 0.01$. The curvature $\kappa_i$ is the error of the linear model of measurement $i$ in the last tested step,
divided by the square of the step size. It estimates the second-order Taylor term (Eq. 42). The second term of
Eq. (37) is the edge margin. It keeps a measurement that is on its edge away from it, and it becomes smaller with the
radius.

A measurement can be outside its band at $\mathbf{p}$, although it fits. Its excess at $\mathbf{p}$ is
$E_i = \max\left(|\operatorname{miss}_i| - b_i,\ 0\right)$. The step can use an excess $e_i$ that is not larger than $E_i$.

$$\left|\operatorname{miss}_i + \mathbf{S}_i\mathbf{s}\right| \le b_i + e_i, \qquad 0 \le e_i \le E_i,
\qquad i \in \mathcal{G} \qquad (38)$$

Thus the step $\mathbf{s} = \mathbf{0}$ always satisfies Eq. (38), and no measurement goes further outside its band.

## Two linear programs

Both programs have Eq. (38), the rows of the laws (Eq. 19), and three conditions on the step.

$$|s_j| \le r\, w_j, \qquad p_j^{-} \le p_j + s_j \le p_j^{+}, \qquad
s_k \le 0 \ \text{(low corner)} \ \text{ or } \ s_k \ge 0 \ \text{(high corner)} \qquad (39)$$

The first condition is the trust square. The second keeps the point in the allowed box. The third makes sure that a
step never moves $p_k$ away from its corner.

The first program runs only when some measurement is outside its band at $\mathbf{p}$. It moves these measurements
back inside their band.

$$e^{*} = \min_{\mathbf{s},\,\mathbf{e}} \ \sum_{i \in \mathcal{G}} \frac{e_i}{u_i} \qquad (40)$$

The second program moves $p_k$ as far as possible toward its corner. It must not increase the total excess of the
first program.

$$\min_{\mathbf{s},\,\mathbf{e}} \ \pm s_k \quad \text{subject to} \quad
\sum_{i \in \mathcal{G}} \frac{e_i}{u_i} \le e^{*} + 10^{-6}\left(1 + e^{*}\right) \qquad (41)$$

The sign is $+$ for the low corner and $-$ for the high corner. The small addition in Eq. (41) is for the tolerance
of the solver (HiGHS).

## Test the step by direct simulation

The walk tests the step only when it moves something. It moves $p_k$ when $|s_k| \ge \varepsilon\, w_k$. It moves
measurements inside when the total excess becomes smaller and $\max_j |s_j|/w_j \ge \varepsilon$. The end tolerance
is $\varepsilon = 10^{-3}$. When the step does neither, the walk halves $r$, and the margin of Eq. (37) becomes 2 to 4
times smaller.

When the walk tests a step, it simulates every measurement of the group at $\mathbf{p} + \mathbf{s}$. The error of the
linear model gives the new curvature.

$$\delta_i = \left|\operatorname{miss}_i(\mathbf{p} + \mathbf{s}) - \left(\operatorname{miss}_i + \mathbf{S}_i\mathbf{s}\right)\right|,
\qquad \kappa_i \leftarrow \max\left(0.5\,\kappa_i,\ \frac{\delta_i}{\left(\max_j |s_j|/w_j\right)^2}\right) \qquad (42)$$

There are two results.

- **Every measurement of the group fits.** The walk moves to $\mathbf{p} + \mathbf{s}$. The radius doubles when the
  step moved $p_k$ by at least $\varepsilon\, w_k$. If not, the radius halves.
- **Some measurement misses.** Bisection on the line $\mathbf{p} + t\,\mathbf{s}$, $0 \le t \le 1$, finds the last
  point that fits, to $\varepsilon$ of the allowed width. The walk moves to that point (a line search), and the radius
  halves.

Each point where the walk moves is in $F$. Direct simulation checked the measurements, and the rows of the laws are
linear, so every point on the line from $\mathbf{p}$ to $\mathbf{p} + \mathbf{s}$ keeps them.

## Stop

A walk stops in one of three conditions.

- The programs give no step to test, and every margin is zero.
- The radius becomes smaller than $\varepsilon$.
- The walk did $R_{\max}$ rounds. $R_{\max}$ is 40 in the standard settings and 100 in the physical run.

The last point of the walk is the corner of that walk.

# The verified range

The verified points are the start point and the $2N$ corners. Direct simulation checks the group at each of them
again, and the code searches each of them for a break of a law between the grid temperatures. A point counts only when
every measurement of the group fits there and every law holds there.

$$\mathcal{V} = \left\{\mathbf{q} \in \left\{\mathbf{p}^{s},\ \mathbf{p}^{1,\operatorname{low}},\ \mathbf{p}^{1,\operatorname{high}},
\ \dots,\ \mathbf{p}^{N,\operatorname{high}}\right\} :\ \mathbf{q} \in F\right\} \qquad (43)$$

$$p_k^{\operatorname{ver,low}} = \min_{\mathbf{q} \in \mathcal{V}} q_k, \qquad
p_k^{\operatorname{ver,high}} = \max_{\mathbf{q} \in \mathcal{V}} q_k \qquad (44)$$

Each end of a verified range is the value of $p_k$ at a point of $F$. Thus the verified range is inside the true
range.

$$\min_{F} p_k \ \le\ p_k^{\operatorname{ver,low}} \ \le\ p_k^{\operatorname{ver,high}} \ \le\ \max_{F} p_k \qquad (45)$$

The verified range is an inner bound. The true range can be wider, and the verified range alone does not show by how
much.

The report marks three cases for each end.

- The end is at the allowed limit of its own parameter, within $\varepsilon\, w_k$. Then the allowed box stops the
  end, and the measurements do not.
- At the point of the end, other parameters are at their allowed limits. Their limits can also stop the end.
- At the point of the end, rows of the laws are on their limit. The report names these rows.

The report also gives the base point of each parameter that moved in Eq. (21), and the joint shift of Eq. (26).

The corners of a walk lie on the edge of $F$, and at most corners a measurement is on the edge of its band. A small
change of the model can thus move a corner out of $F$. When the rate constant of OH + H~2~O~2~ in GRI-Mech 3.0 was
capped at the collision limit, the predictions changed by at most 0.44 % of the uncertainty, but one measurement left
its band at 21 of the 31 verified points. A verified range is therefore a statement about one model, as it is.

# What the verified range does not yet give

- **How far the true end is.** Eq. (45) is one-sided. A check that simulates the group a small distance beyond each
  verified end can show whether the walk stopped short. The minimal code does not have this check yet.
- **Ends that the allowed box holds.** When an end is at an allowed limit, a wider allowed range can move it. Widening
  of the allowed ranges moves such limits outward and walks again. It never moves a limit that the rate network or a
  law sets. The physical run did not include it.
- **A proven outer bound.** An outer bound needs a model of each miss over a region and a proof that no point of $F$
  passes the bound. The proven range is a separate part of the framework, and this document does not describe it.
- **The largest group.** The group is the result of a local search. A different start can give a different group.
- **Ranges that do not depend on the fixed parameters.** The ranges are conditional on the base values of the fixed
  parameters (Eq. 26).

# Appendix A. Symbols

| Symbol | Meaning |
|---|---|
| $i$, $n$ | measurement index, number of measurements |
| $m$, $M$ | model (mechanism) index, number of models |
| $j$, $k$, $N$ | parameter indices ($k$ is the parameter of a walk), number of active parameters |
| $q$ | rate term: one rate constant in one direction |
| $y_i$ | $\ln \tau_i^{\operatorname{meas}}$, the measured delay on the logarithmic scale |
| $Y_{i,m}$ | $\ln \tau_{i,m}^{\operatorname{sim}}$, the predicted delay of model $m$ |
| $\sigma_i$ | relative standard deviation of measurement $i$ (from its data file) |
| $u_i$ | $\ln(1 + 2\sigma_i)$, the measurement uncertainty at two standard deviations |
| $\operatorname{miss}_i(\mathbf{p})$ | $\ln \tau_i^{\operatorname{sim}}(\mathbf{p}) - y_i$ |
| $T_a$ | anchor temperatures, at equal steps in $1/T$ |
| $T_i^{\operatorname{init}}$, $T_i^{\operatorname{eq}}$ | initial temperature and constant-volume equilibrium temperature of measurement $i$ |
| $T_{\operatorname{lo}}$, $T_{\operatorname{hi}}$ | the temperature range that the simulations use |
| $p_j$ | parameter $j$ ($\ln k$, $\ln k_0$, $\ln k_\infty$, $F_{\operatorname{cent}}$ or a collider ratio) |
| $\mathbf{p}_m^{0}$ | published point of model $m$ |
| $\mathbf{p}^{b}$ | base point: the nearest point of the box that obeys every law |
| $\mathbf{p}_{\operatorname{fix}}^{b}$ | base values of the fixed (not active) parameters |
| $p_j^{-}$, $p_j^{+}$, $w_j$ | allowed low limit, allowed high limit, allowed width |
| $\mathcal{B}$ | allowed box |
| $f$ | factor of the allowed-range rule ($f = 2$) |
| $\mathbf{a}_q(T)$ | weights of the parameters in $\ln k_q(T)$ |
| $Z_q(T)$ | Lennard-Jones collision rate constant of the reactants of rate term $q$ |
| $n_{\min}$ | lowest local temperature exponent ($-1$) |
| $K_c(T)$ | equilibrium constant from the ATcT thermochemistry |
| $\mathbf{G}$, $\mathbf{g}$ | rows of the laws, $\mathbf{G}\mathbf{p} \le \mathbf{g}$ |
| $\Delta T$ | step of the temperature grid of the laws (10 K) |
| $S_{ij}$ | sensitivity (slope) $\partial\,\operatorname{miss}_i / \partial p_j$ |
| $h_j$ | finite-difference step (0.05 for logarithms, 0.02 for $F_{\operatorname{cent}}$) |
| $c_{ij}$ | linear change of prediction $i$ across the allowed range of $p_j$, in units of $u_i$ |
| $d_i$ | joint shift of prediction $i$ from all fixed parameters, in units of $u_i$ |
| $\mathbf{s}$ | step from the current point |
| $z_i$ | switch of the mixed-integer program (1: measurement $i$ must fit) |
| $\beta_i$ | constant that switches off the conditions of measurement $i$ |
| $\rho$ | half-width of the trust square of the group search, in parameter units |
| $\mathcal{G}$ | the group of measurements |
| $\mathbf{p}^{s}$ | start point (the last point of the group search) |
| $F$ | feasible set of the group, with the laws |
| $r$, $r_0$ | radius of the trust square of the walk, as a fraction of each allowed width; its first value |
| $b_i$, $\mu_i$ | band and margin of measurement $i$ |
| $\kappa_i$ | curvature estimate of measurement $i$ |
| $\eta$ | edge-margin factor (0.01) |
| $E_i$, $e_i$ | excess at the current point, excess of the step |
| $\varepsilon$ | end tolerance ($10^{-3}$ of the allowed width) |
| $R_{\max}$ | largest number of rounds of a walk |
| $\mathcal{V}$ | verified points that count |

# Appendix B. Code map

All files are in the folder `minimal/` of the k-ranges code. The job keys `parameters.collision_cap` and
`parameters.base_point` switch on Eqs. (20) and (21). The priors file `data/priors_laws.yaml` gives the grid step of
Eq. (18) and the local form of Eq. (16). `checks/check_laws.py` checks these parts against Cantera and a second
solver.

| Part of the framework | File | Function |
|---|---|---|
| Measurement uncertainty, Eq. (2) | `measurements.py` | the column `uncertainty_2sigma` |
| Miss and fit test, Eqs. (4) and (5) | `fit_test.py`, `problem.py` | `misses`, `fits` |
| ATcT enthalpies of formation | `thermo.py` | (module) |
| Anchors and Arrhenius-form change, Eqs. (7) and (8) | `parameter_space.py` | `anchor_temperatures`, `arrhenius_offset`, `ln_k_offset` |
| Allowed range, Eq. (10), and the network range | `parameter_space.py` | (module), `add_network_ranges` |
| Temperature range, Eq. (12) | `temperature_range.py` | `equilibrium_temperature`, `range_of`, `grid` |
| Linear form of $\ln k$, Eq. (13) | `priors.py` | `linear_form`, `term_weights` |
| Collision limit and detailed balance, Eqs. (14), (15) and (17) | `priors.py` | `ln_collision_rate`, `rows_of` |
| Floor of the local temperature exponent, Eq. (16) | `priors.py` | `anchor_weight_slopes`, `linear_form`, `rows_of` |
| Rows on the grid of $[T_{\operatorname{lo}}, T_{\operatorname{hi}}]$, Eq. (18) | `priors.py` | `law_temperatures` |
| Rows on a step, Eq. (19) | `priors.py` | `step_rows` |
| Allowed box within the laws, Eq. (20) | `priors.py`, `main.py` | `collision_caps`, `cap_allowed_ranges` |
| Base point, Eq. (21) | `base_point.py`, `parameter_space.py` | `nearest_point`, `base_table`, `base_values` |
| Sensitivities and active parameters, Eqs. (22) and (23) | `sensitivities.py` | `perturbed_delays`, `active_rows` |
| Joint shift, Eq. (26) | `sensitivities.py`, `main.py` | `joint_shift`, `report_joint_shift` |
| Forward and central slopes, Eqs. (27) and (36) | `problem.py` | `slopes`, `central_slopes` |
| Mixed-integer program and group search, Eqs. (29) to (34) | `largest_group.py` | `largest_group_step`, `search` |
| Two linear programs, Eqs. (37) to (41) | `walk_to_corners.py` | `corner_step` |
| Bisection, curvature and radius, Eq. (42) | `walk_to_corners.py` | `last_fitting_point`, `walk` |
| Verified range and limit marks, Eqs. (43) to (45) | `verified_range.py` | `verified_table`, `mark_allowed_limits`, `mark_priors` |
| Search for a break between the grid temperatures | `law_cuts.py` | `failures`, `peak_temperatures` |
| Loop of added temperatures | `base_point.py`, `main.py`, `law_cuts.py` | `base_table`, `find_largest_group`, `repaired_corners`, `add` |
| Laws at each verified point | `main.py` | `check_laws_between_grid` |
| Rows without an active parameter | `main.py` | `report_fixed_rows` |
| Widening of the allowed ranges | `widen_allowed.py` | (module) |

# Appendix C. Settings

| Setting | Value | Where it acts |
|---|---|---|
| Uncertainty | $2\sigma$ | Eq. (2) |
| Number of anchors | 3 | Eq. (8) |
| Allowed factor $f$ | 2 | Eq. (10) |
| $F_{\operatorname{cent}}$ margin and limits | 0.2; 0.05 to 1.0 | allowed range of $F_{\operatorname{cent}}$ |
| Network range | 2 standard deviations | allowed range at a covered anchor |
| Temperature range | from the measurements (1000 to 3065 K for hydrogen) | Eq. (12) |
| Collision-limit factor | 1 | Eq. (14) |
| Lowest temperature exponent $n_{\min}$ | $-1$ | Eq. (16) |
| Grid step of the laws $\Delta T$ | 10 K, with the temperatures that the loop adds | Eq. (18) |
| Search for a break between the grid temperatures | 1 K grid and the peak of each local maximum; a break is an excess above $10^{-9}$; at most 10 rounds | Eq. (18) |
| Finite-difference steps $h_j$ | 0.05; 0.02 for $F_{\operatorname{cent}}$ | Eqs. (22), (27), (36) |
| Active limit | 3 | Eq. (23) |
| Group search: first and smallest $\rho$ | 0.3; 0.01 | Eq. (32) |
| Time limit of one mixed-integer program | 300 s | Eq. (29) |
| Walk: first radius $r_0$ | 0.05 of the allowed width | Eqs. (37), (39) |
| End tolerance $\varepsilon$ | $10^{-3}$ of the allowed width | test, bisection, stop |
| Curvature memory | 0.5 | Eq. (42) |
| Edge margin $\eta$ | 0.01 | Eq. (37) |
| Largest number of rounds $R_{\max}$ | 40 (standard); 100 (physical run) | stop |
