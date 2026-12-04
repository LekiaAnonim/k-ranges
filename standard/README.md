# The full code of steps 8 to 10

This folder has the full code of steps 8 to 10, with every addition that a test showed to be necessary. It uses
steps 1 to 7 of the folder `minimal`. We test each addition here before it goes into the minimal code.
`minimal/README.md` gives the limitations of the minimal code, and the addition of this folder for each limitation.

| Step | File | It finds |
|---|---|---|
| 8a | `start_point.py` | the group of each mechanism and a start point, with the total excess and the move to the middle |
| 8c | `common_group.py` | the shared group: the largest set of measurements that fits in all mechanisms |
| 8b | `surrogate.py` and `region.py` | the samples and the quadratic surrogates in the ridge region |
| 9 | `verified_ranges.py` | the verified ranges, with surrogates in pieces and direct simulation at each end |
| 10 | `proven_ranges.py` | the proven ranges, with pieces, the test of epsilon at the bounds and the growth of the region |

PLAN.md gives each step and its check. Run a module from the folder k_ranges, for example:

```
python -m standard.start_point "GRI-Mech 3.0" --active-limit 5 --out results/start_point_test
python -m checks.check_start_point --out results/start_point_test
```
