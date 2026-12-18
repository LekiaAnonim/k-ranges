# The figures of the limitations

Written by `minimal/figures/limitation_figures.py`. Do not edit the numbers by hand.

## limitation_1_group

![limitation_1_group](limitation_1_group.png)

The search of step 8, part 1 stops at a group that is too small. Sky squares: the points of the map where the largest group fits (direct simulation, 61 x 61 points). Pale vermilion squares: the points where only the group of the minimal code fits. Black square: the published point. Arrow: the kept step. Circle: the end of the search. Crosses: trial steps that the search rejected. Panel (a) shows a part of the allowed box. Burke H2: the largest group of the map is ABC; the search stops at BC. In its 5 rejected rounds, the linear model predicted 3, 3, 2, 2, 2 measurements and direct simulation gave 1, 1, 2, 2, 2. GRI-Mech 3.0: the largest group of the map is AB; the search stops at C. In its 5 rejected rounds, the linear model predicted 1, 1, 1, 1, 1 measurements and direct simulation gave 0, 1, 0, 1, 1. Files: results1/minimal_test/limitation_figures/search_*.csv and fine_map_*.npz, and results1/minimal_test/hand/*_group.npz.

## limitation_2_edge

![limitation_2_edge](limitation_2_edge.png)

At the start point of the walk, some measurements of the group are on the edge of their uncertainty. GRI-Mech 3.0, laptop test, the group of the full step 8a (420 of 650 measurements). 10 measurements are above 0.99 u (largest 0.9953 u). A step of the walk that moves one of them a little outward is rejected. File: results1/minimal_test/gri_from_step_8a/GRI-Mech_3.0_group.npz.

## limitation_3_curvature

![limitation_3_curvature](limitation_3_curvature.png)

Why the stage 0 walk stopped short. GRI-Mech 3.0 on the hand-worked example, group AB. From the point where the walk without additions stopped (the low corner of ln k0(Ar)), its linear program gives a step with a trust radius of 0.05 of the allowed width. The program keeps measurement B exactly on its edge in the linear model with forward-difference slopes (1.000 at the end of the step). Direct simulation (21 points, black) gives 1.026: B leaves its uncertainty after 0.05 of the step, thus the walk rejects the step. Along the step, direct simulation is almost a straight line (largest distance from the straight line 0.0005 u). The error is in the slope: a forward difference with a step of h = 0.05 in ln k has an error of about the curvature of ln tau times h / 2. The linear model with central-difference slopes (stage 3, blue) gives 1.024 for B and -0.41 for A, close to direct simulation (-0.36); the forward slopes give -0.92 for A. File: results1/minimal_test/limitation_figures/curvature_step.npz.

## limitation_3_walk

![limitation_3_walk](limitation_3_walk.png)

The walk stopped short of the corners; three additions fixed it (2026-12-04). (a) GRI-Mech 3.0 on the hand-worked example, the group AB of the grid. Sky squares: F from direct simulation. Dotted lines: the low and high end of ln k0(Ar) of the full walk. Crosses: the corners of the walk without additions (stage 0); its largest shortfall is 0.163. Circles: the corners of stage 3 (margin, bisection and central differences); its largest shortfall is 0.0011. (b) GRI-Mech 3.0 in the laptop test, 10 active parameters and the group of the full step 8a. Each mark is the verified width of one parameter divided by the width of the full walk; the bar is the median (stage 0: 0.040, stage 1: 0.176, stage 2: 0.764, stage 3: 1.006). Files: results1/minimal_test/walk_stages/.

## limitation_4_cost

![limitation_4_cost](limitation_4_cost.png)

The walk is expensive. GRI-Mech 3.0, laptop test: n = 10 active parameters, a group of 420 measurements, 20 walks. The minimal walk of stage 3 used 666,960 direct simulations in 128 rounds, 12.4 for each measurement in each round. Each new point needs central slopes: 2n simulations of each measurement of the group. Thus the cost grows about as n squared (2n walks, each with slopes of 2n simulations). Files: results1/minimal_test/walk_stages/*/gri/GRI-Mech_3.0_corners.npz and full_walk_reference/GRI-Mech_3.0_walked.csv. The README gives 21,000 direct simulations for the end-targeted active learning prototype; no result file of that run exists, thus it is not plotted.

## limitation_5_beyond

![limitation_5_beyond](limitation_5_beyond.png)

Nothing tests how far F goes past a verified end. GRI-Mech 3.0 on the hand-worked example, group AB, the walk without the additions of limitation 3 (stage 0). Sky squares: F from direct simulation on a 41 x 41 grid of this window. The verified low end of ln k0(Ar) is 34.8565 (dashed line); F goes on to 34.6938, the end of the full walk (dotted line), 0.163 further; 78 squares of F are past the verified end. Circles: the check grid (steps 0.080 and 0.072); black where the group fits. Its lowest fitting point is at 34.9026, inside the verified range, thus the check reports a shortfall of 0. Files: results1/minimal_test/walk_stages/walk_0_none/hand, full_walk_reference/hand_check.csv, results1/verified_ranges_check/grid_GRI-Mech_3.0.npz and results1/minimal_test/limitation_figures/zoom_map_GRI-Mech_3.0.npz.

## limitation_6_quadratic

![limitation_6_quadratic](limitation_6_quadratic.png)

One quadratic is not accurate over the whole region of step 10. (a) GRI-Mech 3.0 on the hand-worked example after the walk fix, measurement A. Colour: the error of its quadratic against direct simulation (61 x 61 map) in the region, in uncertainties; largest 17.15 u. White circles: the 15 points of the fit. Vermilion diamonds: the 3 held-back points; epsilon is their largest error, 8.76 u. The vermilion line encloses the points where the error is larger than epsilon. (b) The largest epsilon / u of each mechanism (Burke H2 0.653, Glarborg 2018 0.779, GRI-Mech 3.0 8.761). File: results1/minimal_test/hand_grid_start_fixed_walk/*_region.npz.

## limitation_7_false_bound

![limitation_7_false_bound](limitation_7_false_bound.png)

A proven bound can be false. GRI-Mech 3.0 on the hand-worked example after the walk fix, group AB. Sky squares: F from direct simulation. Orange squares: the points inside the region (dashed purple box) where the quadratics of step 10 say that the group fits (|quadratic| <= u + epsilon). Step 10 gives the low end of ln k as 24.3031 (vermilion line). The black box in (a) is the window of (b) (41 x 41 points). The walk verified a corner at ln k = 24.2038 by direct simulation, below this bound; 46 squares of F in the window are below the bound, and check 4 finds 5 points that fit 0.01 below it. The quadratics are wrong there by more than epsilon (limitation 6), thus the relaxation removes points that fit. Files: results1/minimal_test/hand_grid_start_fixed_walk/GRI-Mech_3.0_proven.csv, _region.npz, _corners.npz and check_on_grid.csv, and results1/minimal_test/limitation_figures/fine_map_GRI-Mech_3.0.npz and zoom_map_GRI-Mech_3.0.npz.

## limitation_8_region

![limitation_8_region](limitation_8_region.png)

The region of step 10 is too small when the walk stops short. Glarborg 2018 on the hand-worked example, group ABC, the walk before the fix of limitation 3. The region is the box where step 10 samples, fits the quadratics and finds the bounds: its centre is the middle of the verified ranges, its half-width is 1.5 times half the verified width, and it is cut at the allowed limits. (a) Sky squares: F from direct simulation (61 x 61 map). Vermilion box: the verified ranges, ln k0(Ar) 34.6636 to 34.8628 and ln k 24.1087 to 24.2495. Dashed purple box: the region, ln k0(Ar) 34.6636 to 34.9126 and ln k 24.0735 to 24.2847. (b) The black box of (a) on a 41 x 41 grid. The dotted line is the high end of the full walk, 34.9542. 20 squares of F are past the high face of the region. Step 10 finds that the face fails, thus no range of this mechanism is proven. Files: results1/minimal_test/hand_grid_start/Glarborg_2018_proven.csv and results1/minimal_test/limitation_figures/fine_map_Glarborg_2018.npz and zoom_map_Glarborg_2018.npz.

## limitation_9_island

![limitation_9_island](limitation_9_island.png)

A schematic, with no data. The face test of step 10 shows that the part of F that contains the start point stays in the region. It cannot show that no other part of F exists in the allowed box. No run has shown such a part yet; the full code has the same limitation (step 10b, not written).
