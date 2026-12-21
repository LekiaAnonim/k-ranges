# Partners and end holders of the verified ranges: GRI-Mech 3.0

Made by tradeoffs/partner_report.py from the cluster run of steps 8.2 and 9 (100 rounds per walk), without new simulations. Read the module docstring for the definitions.

0 of the 34 walks used all 100 rounds. When such a walk gives an end that is not at an allowed bound, the true end of F can be farther.

A range is wide when its factor is at least 1.5. The factor is exp(verified high - verified low) on the quantity (k, k0 or the ratio of k0).

## Summary

| Row | Parameter | Factor | Low end held by | High end held by | Main partners |
|---|---|---|---|---|---|
| 6 | k of H + HO2 <=> H2 + O2 at 1000 K | 11.95 | its own allowed bound | its own allowed bound | row 12 k of H + HO2 <=> OH + OH at 1000 K (73 %); row 38 k of H2 + O <=> H + OH at 1000 K (11 %) |
| 12 | k of H + HO2 <=> OH + OH at 1000 K | 6.28 | its own allowed bound | its own allowed bound | row 35 k of H + O2 <=> O + OH at 1000 K (32 %); row 0 k of H + H2O2 <=> H2 + HO2 at 1000 K (28 %); row 6 k of H + HO2 <=> H2 + O2 at 1000 K (17 %) |
| 27 | k0(Ar) of H + O2 <=> HO2 at 2554 K | 3.42 | the data and the bounds of other parameters | its own allowed bound | row 35 k of H + O2 <=> O + OH at 1000 K (105 %); row 12 k of H + HO2 <=> OH + OH at 1000 K (-71 %); row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K (68 %) |
| 1 | k of H + H2O2 <=> H2 + HO2 at 1437 K | 2.47 | the data and the bounds of other parameters | the data and the bounds of other parameters | row 12 k of H + HO2 <=> OH + OH at 1000 K (76 %); row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K (56 %); row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K (-45 %) |
| 13 | k of H + HO2 <=> OH + OH at 1437 K | 2.14 | its own allowed bound | the data | row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K (63 %); row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K (-35 %); row 6 k of H + HO2 <=> H2 + O2 at 1000 K (33 %) |
| 67 | k0(Ar) of H2O2 <=> OH + OH at 1000 K | 1.84 | the data and the bounds of other parameters | its own allowed bound | row 0 k of H + H2O2 <=> H2 + HO2 at 1000 K (146 %); row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K (53 %); row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K (-39 %) |
| 38 | k of H2 + O <=> H + OH at 1000 K | 1.70 | the data and the bounds of other parameters | the data and the bounds of other parameters | row 12 k of H + HO2 <=> OH + OH at 1000 K (113 %); row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K (-32 %); row 6 k of H + HO2 <=> H2 + O2 at 1000 K (30 %) |
| 34 | k0(O2)/k0(Ar) of H + O2 <=> HO2 at 1437 K | 1.69 | the data and the bounds of other parameters | the data and the bounds of other parameters | row 35 k of H + O2 <=> O + OH at 1000 K (-250 %); row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K (190 %); row 12 k of H + HO2 <=> OH + OH at 1000 K (58 %) |
| 37 | k of H + O2 <=> O + OH at 2554 K | 1.49 | the data and the bounds of other parameters | the data and the bounds of other parameters | row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K (172 %); row 12 k of H + HO2 <=> OH + OH at 1000 K (103 %); row 35 k of H + O2 <=> O + OH at 1000 K (-85 %) |
| 0 | k of H + H2O2 <=> H2 + HO2 at 1000 K | 1.42 | the data and the bounds of other parameters | its own allowed bound | row 12 k of H + HO2 <=> OH + OH at 1000 K (84 %); row 35 k of H + O2 <=> O + OH at 1000 K (-66 %); row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K (63 %) |
| 35 | k of H + O2 <=> O + OH at 1000 K | 1.22 | the data and the bounds of other parameters | the data and the bounds of other parameters | row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K (66 %); row 12 k of H + HO2 <=> OH + OH at 1000 K (42 %) |
| 31 | k0(H2)/k0(Ar) of H + O2 <=> HO2 at 1437 K | 1.21 | the data and the bounds of other parameters | the data | row 12 k of H + HO2 <=> OH + OH at 1000 K (96 %); row 35 k of H + O2 <=> O + OH at 1000 K (78 %); row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K (-57 %) |
| 26 | k0(Ar) of H + O2 <=> HO2 at 1437 K | 1.20 | the data and the bounds of other parameters | the data and the bounds of other parameters | row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K (44 %); row 13 k of H + HO2 <=> OH + OH at 1437 K (32 %); row 12 k of H + HO2 <=> OH + OH at 1000 K (-25 %) |
| 25 | k0(Ar) of H + O2 <=> HO2 at 1000 K | 1.18 | the data and the bounds of other parameters | the data and the bounds of other parameters | row 35 k of H + O2 <=> O + OH at 1000 K (107 %); row 12 k of H + HO2 <=> OH + OH at 1000 K (-25 %); row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K (-17 %) |
| 32 | k0(H2O)/k0(Ar) of H + O2 <=> HO2 at 1437 K | 1.11 | the data and the bounds of other parameters | the data and the bounds of other parameters | row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K (139 %); row 1 k of H + H2O2 <=> H2 + HO2 at 1437 K (65 %); row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K (-56 %) |
| 33 | k0(N2)/k0(Ar) of H + O2 <=> HO2 at 1437 K | 1.06 | the data and the bounds of other parameters | the data | row 35 k of H + O2 <=> O + OH at 1000 K (-78 %); row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K (67 %); row 12 k of H + HO2 <=> OH + OH at 1000 K (39 %) |
| 36 | k of H + O2 <=> O + OH at 1437 K | 1.03 | the data and the bounds of other parameters | the data and the bounds of other parameters | row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K (235 %); row 13 k of H + HO2 <=> OH + OH at 1437 K (154 %); row 35 k of H + O2 <=> O + OH at 1000 K (-128 %) |

## Each range

### Row 6: k of H + HO2 <=> H2 + O2 at 1000 K

Verified range 29.108 to 31.589: a factor of 11.95 on the quantity (wide).

Partners (between the low end point and the high end point; the partners listed cancel together 84 % of the effect, all parameters 85 %):
- row 12 k of H + HO2 <=> OH + OH at 1000 K: x 6.20, cancels 73 %
- row 38 k of H2 + O <=> H + OH at 1000 K: x 0.65, cancels 11 %

Low end 29.108, held by its own allowed bound. The point comes from the low walk of row 6 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 17: Naumann_2011 (4: 1005-1165 K, 4.1-17.8 atm, Ar/N2; 0 too slow, 4 too fast); Herzler_2009 (2: 1094-1456 K, 0.87-14.9 atm, Ar; 1 too slow, 1 too fast); Petersen_2003 (2: 1096-1305 K, 1-1 atm, Ar; 2 too slow, 0 too fast); Wang_2003 (2: 1030-1166 K, 4-4 atm, N2; 1 too slow, 1 too fast); Cheng_1984 (1: 1026-1026 K, 1.9-1.9 atm, Ar; 1 too slow, 0 too fast); Fujimoto_1967 (1: 1018-1018 K, 2.45-2.45 atm, Ar; 0 too slow, 1 too fast); Pang_2009 (1: 1000-1000 K, 3.65-3.65 atm, Ar; 1 too slow, 0 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Skinner_1965 (1: 1004-1004 K, 5-5 atm, Ar; 1 too slow, 0 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)
High end 31.589, held by its own allowed bound. The point comes from the high walk of row 6 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 12 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 10: Herzler_2009 (3: 1002-1456 K, 0.87-4.12 atm, Ar; 0 too slow, 3 too fast); Petersen_1996 (2: 1361-1684 K, 64-64 atm, Ar; 1 too slow, 1 too fast); Naumann_2011 (1: 1060-1060 K, 15.5-15.5 atm, N2; 1 too slow, 0 too fast); Petersen_2003 (1: 1305-1305 K, 1-1 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Slack_1977 (1: 1024-1024 K, 2-2 atm, N2; 1 too slow, 0 too fast); Wang_2003 (1: 1301-1301 K, 4-4 atm, N2; 0 too slow, 1 too fast)

### Row 12: k of H + HO2 <=> OH + OH at 1000 K

Verified range 30.830 to 32.667: a factor of 6.28 on the quantity (wide).

Partners (between the low end point and the high end point; the partners listed cancel together 92 % of the effect, all parameters 95 %):
- row 35 k of H + O2 <=> O + OH at 1000 K: x 0.95, cancels 32 %
- row 0 k of H + H2O2 <=> H2 + HO2 at 1000 K: x 0.71, cancels 28 %
- row 6 k of H + HO2 <=> H2 + O2 at 1000 K: x 5.08, cancels 17 %
- row 31 k0(H2)/k0(Ar) of H + O2 <=> HO2 at 1437 K: x 1.11, cancels 14 %
- row 38 k of H2 + O <=> H + OH at 1000 K: x 0.72, cancels 12 %
- row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K: x 0.98, cancels -11 %

Low end 30.830, held by its own allowed bound. The point comes from the low walk of row 12 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 16: Naumann_2011 (4: 1005-1165 K, 4.1-17.8 atm, Ar/N2; 0 too slow, 4 too fast); Wang_2003 (3: 1030-1210 K, 4-4 atm, N2; 2 too slow, 1 too fast); Fujimoto_1967 (2: 1018-1023 K, 2.45-2.47 atm, Ar; 0 too slow, 2 too fast); Cheng_1984 (1: 1026-1026 K, 1.9-1.9 atm, Ar; 1 too slow, 0 too fast); Herzler_2009 (1: 1456-1456 K, 0.87-0.87 atm, Ar; 0 too slow, 1 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Petersen_2003 (1: 1305-1305 K, 1-1 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Skinner_1965 (1: 1004-1004 K, 5-5 atm, Ar; 1 too slow, 0 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)
High end 32.667, held by its own allowed bound. The point comes from the low walk of row 0 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 15: Naumann_2011 (6: 1012-1183 K, 3.36-17.3 atm, Ar/N2; 1 too slow, 5 too fast); Herzler_2009 (4: 1018-1456 K, 0.87-16 atm, Ar; 2 too slow, 2 too fast); Wang_2003 (2: 1061-1301 K, 4-4 atm, N2; 1 too slow, 1 too fast); Petersen_1996 (1: 1361-1361 K, 64-64 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Slack_1977 (1: 1004-1004 K, 2-2 atm, N2; 1 too slow, 0 too fast)

### Row 27: k0(Ar) of H + O2 <=> HO2 at 2554 K

Verified range 34.278 to 35.507: a factor of 3.42 on the quantity (wide).

Partners (between the low end point and the high end point; the partners listed cancel together 94 % of the effect, all parameters 97 %):
- row 35 k of H + O2 <=> O + OH at 1000 K: x 0.88, cancels 105 %
- row 12 k of H + HO2 <=> OH + OH at 1000 K: x 3.20, cancels -71 %
- row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K: x 1.11, cancels 68 %
- row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K: x 0.94, cancels -47 %
- row 1 k of H + H2O2 <=> H2 + HO2 at 1437 K: x 0.47, cancels 44 %
- row 13 k of H + HO2 <=> OH + OH at 1437 K: x 1.77, cancels -35 %
- row 37 k of H + O2 <=> O + OH at 2554 K: x 1.24, cancels 20 %
- row 36 k of H + O2 <=> O + OH at 1437 K: x 0.99, cancels 10 %

Low end 34.278, held by the data and the bounds of other parameters. The point comes from the high walk of row 36 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 13 at its allowed low, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 14: Herzler_2009 (4: 1002-1456 K, 0.87-14.9 atm, Ar; 1 too slow, 3 too fast); Naumann_2011 (4: 1052-1183 K, 3.36-17.8 atm, Ar/N2; 1 too slow, 3 too fast); Wang_2003 (3: 1030-1301 K, 4-4 atm, N2; 2 too slow, 1 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)
High end 35.507, held by its own allowed bound. The point comes from the low walk of row 1 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 12 at its allowed high, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 13: Herzler_2009 (5: 1002-1456 K, 0.87-14.9 atm, Ar; 2 too slow, 3 too fast); Naumann_2011 (3: 1060-1165 K, 4.1-17.8 atm, Ar/N2; 0 too slow, 3 too fast); Wang_2003 (2: 1199-1301 K, 4-9.5 atm, N2; 1 too slow, 1 too fast); Petersen_1996 (1: 1361-1361 K, 64-64 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Slack_1977 (1: 1024-1024 K, 2-2 atm, N2; 1 too slow, 0 too fast)

### Row 1: k of H + H2O2 <=> H2 + HO2 at 1437 K

Verified range 27.621 to 28.525: a factor of 2.47 on the quantity (wide).

Partners (between the low end point and the high end point; the partners listed cancel together 86 % of the effect, all parameters 77 %):
- row 12 k of H + HO2 <=> OH + OH at 1000 K: x 0.35, cancels 76 %
- row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K: x 0.44, cancels 56 %
- row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.92, cancels -45 %
- row 13 k of H + HO2 <=> OH + OH at 1437 K: x 0.57, cancels 41 %
- row 6 k of H + HO2 <=> H2 + O2 at 1000 K: x 0.20, cancels -23 %
- row 35 k of H + O2 <=> O + OH at 1000 K: x 1.03, cancels -21 %
- row 0 k of H + H2O2 <=> H2 + HO2 at 1000 K: x 0.89, cancels 18 %
- row 31 k0(H2)/k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.89, cancels -16 %

Low end 27.621, held by the data and the bounds of other parameters. The point comes from the low walk of row 1 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 12 at its allowed high, row 27 at its allowed high, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 13: Herzler_2009 (5: 1002-1456 K, 0.87-14.9 atm, Ar; 2 too slow, 3 too fast); Naumann_2011 (3: 1060-1165 K, 4.1-17.8 atm, Ar/N2; 0 too slow, 3 too fast); Wang_2003 (2: 1199-1301 K, 4-9.5 atm, N2; 1 too slow, 1 too fast); Petersen_1996 (1: 1361-1361 K, 64-64 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Slack_1977 (1: 1024-1024 K, 2-2 atm, N2; 1 too slow, 0 too fast)
High end 28.525, held by the data and the bounds of other parameters. The point comes from the high walk of row 1 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 13 at its allowed low, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 18: Naumann_2011 (5: 1012-1165 K, 3.55-17.8 atm, Ar/N2; 0 too slow, 5 too fast); Wang_2003 (4: 1030-1210 K, 4-4 atm, N2; 3 too slow, 1 too fast); Fujimoto_1967 (2: 1018-1023 K, 2.45-2.47 atm, Ar; 0 too slow, 2 too fast); Cheng_1984 (1: 1026-1026 K, 1.9-1.9 atm, Ar; 1 too slow, 0 too fast); Herzler_2009 (1: 1456-1456 K, 0.87-0.87 atm, Ar; 0 too slow, 1 too fast); Pang_2009 (1: 1000-1000 K, 3.65-3.65 atm, Ar; 1 too slow, 0 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Petersen_2003 (1: 1096-1096 K, 1-1 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)

### Row 13: k of H + HO2 <=> OH + OH at 1437 K

Verified range 30.775 to 31.537: a factor of 2.14 on the quantity (wide).

Partners (between the low end point and the high end point; the partners listed cancel together 86 % of the effect, all parameters 95 %):
- row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K: x 1.07, cancels 63 %
- row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K: x 1.36, cancels -35 %
- row 6 k of H + HO2 <=> H2 + O2 at 1000 K: x 2.67, cancels 33 %
- row 12 k of H + HO2 <=> OH + OH at 1000 K: x 1.27, cancels -29 %
- row 1 k of H + H2O2 <=> H2 + HO2 at 1437 K: x 0.85, cancels 18 %
- row 31 k0(H2)/k0(Ar) of H + O2 <=> HO2 at 1437 K: x 1.07, cancels 18 %
- row 38 k of H2 + O <=> H + OH at 1000 K: x 0.78, cancels 16 %
- row 67 k0(Ar) of H2O2 <=> OH + OH at 1000 K: x 0.85, cancels 11 %
- row 35 k of H + O2 <=> O + OH at 1000 K: x 1.01, cancels -10 %

Low end 30.775, held by its own allowed bound. The point comes from the high walk of row 1 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 18: Naumann_2011 (5: 1012-1165 K, 3.55-17.8 atm, Ar/N2; 0 too slow, 5 too fast); Wang_2003 (4: 1030-1210 K, 4-4 atm, N2; 3 too slow, 1 too fast); Fujimoto_1967 (2: 1018-1023 K, 2.45-2.47 atm, Ar; 0 too slow, 2 too fast); Cheng_1984 (1: 1026-1026 K, 1.9-1.9 atm, Ar; 1 too slow, 0 too fast); Herzler_2009 (1: 1456-1456 K, 0.87-0.87 atm, Ar; 0 too slow, 1 too fast); Pang_2009 (1: 1000-1000 K, 3.65-3.65 atm, Ar; 1 too slow, 0 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Petersen_2003 (1: 1096-1096 K, 1-1 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)
High end 31.537, held by the data. The point comes from the high walk of row 13 (stop: the trust square is smaller than END_TOLERANCE).
- measurements at the edge (|miss| / u >= 0.99): 16: Herzler_2009 (4: 1002-1456 K, 0.87-15.4 atm, Ar; 1 too slow, 3 too fast); Naumann_2011 (3: 1060-1141 K, 4.1-17.3 atm, Ar/N2; 0 too slow, 3 too fast); Wang_2003 (3: 1030-1210 K, 4-4 atm, N2; 2 too slow, 1 too fast); Fujimoto_1967 (2: 1018-1023 K, 2.45-2.47 atm, Ar; 0 too slow, 2 too fast); Petersen_1996 (2: 1361-1684 K, 64-64 atm, Ar; 1 too slow, 1 too fast); Cheng_1984 (1: 1026-1026 K, 1.9-1.9 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast)

### Row 67: k0(Ar) of H2O2 <=> OH + OH at 1000 K

Verified range 16.635 to 17.244: a factor of 1.84 on the quantity (wide).

Partners (between the low end point and the high end point; the partners listed cancel together 132 % of the effect, all parameters 116 %):
- row 0 k of H + H2O2 <=> H2 + HO2 at 1000 K: x 0.71, cancels 146 %
- row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K: x 0.57, cancels 53 %
- row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K: x 0.97, cancels -39 %
- row 35 k of H + O2 <=> O + OH at 1000 K: x 0.98, cancels 22 %
- row 1 k of H + H2O2 <=> H2 + HO2 at 1437 K: x 1.14, cancels -21 %
- row 37 k of H + O2 <=> O + OH at 2554 K: x 0.85, cancels -16 %
- row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.98, cancels -13 %

Low end 16.635, held by the data and the bounds of other parameters. The point comes from the low walk of row 67 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 12 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 17: Herzler_2009 (5: 1002-1456 K, 0.87-15.4 atm, Ar; 1 too slow, 4 too fast); Naumann_2011 (5: 1005-1141 K, 3.55-16.1 atm, Ar/N2; 0 too slow, 5 too fast); Wang_2003 (3: 1061-1301 K, 4-4 atm, N2; 1 too slow, 2 too fast); Petersen_1996 (1: 1361-1361 K, 64-64 atm, Ar; 1 too slow, 0 too fast); Petersen_2003 (1: 1305-1305 K, 1-1 atm, Ar; 1 too slow, 0 too fast); Slack_1977 (1: 1024-1024 K, 2-2 atm, N2; 1 too slow, 0 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)
High end 17.244, held by its own allowed bound. The point comes from the low walk of row 0 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 12 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 15: Naumann_2011 (6: 1012-1183 K, 3.36-17.3 atm, Ar/N2; 1 too slow, 5 too fast); Herzler_2009 (4: 1018-1456 K, 0.87-16 atm, Ar; 2 too slow, 2 too fast); Wang_2003 (2: 1061-1301 K, 4-4 atm, N2; 1 too slow, 1 too fast); Petersen_1996 (1: 1361-1361 K, 64-64 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Slack_1977 (1: 1004-1004 K, 2-2 atm, N2; 1 too slow, 0 too fast)

### Row 38: k of H2 + O <=> H + OH at 1000 K

Verified range 25.966 to 26.495: a factor of 1.70 on the quantity (wide).

Partners (between the low end point and the high end point; the partners listed cancel together 88 % of the effect, all parameters 79 %):
- row 12 k of H + HO2 <=> OH + OH at 1000 K: x 0.22, cancels 113 %
- row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K: x 0.97, cancels -32 %
- row 6 k of H + HO2 <=> H2 + O2 at 1000 K: x 0.11, cancels 30 %
- row 31 k0(H2)/k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.88, cancels -25 %
- row 13 k of H + HO2 <=> OH + OH at 1437 K: x 0.58, cancels 17 %
- row 35 k of H + O2 <=> O + OH at 1000 K: x 1.01, cancels -16 %

Low end 25.966, held by the data and the bounds of other parameters. The point comes from the low walk of row 38 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 12 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 17: Naumann_2011 (5: 1060-1183 K, 3.36-17.3 atm, Ar/N2; 2 too slow, 3 too fast); Herzler_2009 (4: 1002-1160 K, 3.95-14.9 atm, Ar; 2 too slow, 2 too fast); Petersen_1996 (2: 1361-1684 K, 64-64 atm, Ar; 1 too slow, 1 too fast); Wang_2003 (2: 1061-1210 K, 4-4 atm, N2; 2 too slow, 0 too fast); Cheng_1984 (1: 1026-1026 K, 1.9-1.9 atm, Ar; 1 too slow, 0 too fast); Petersen_2003 (1: 1305-1305 K, 1-1 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Slack_1977 (1: 1024-1024 K, 2-2 atm, N2; 1 too slow, 0 too fast)
High end 26.495, held by the data and the bounds of other parameters. The point comes from the high walk of row 38 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 16: Naumann_2011 (5: 1012-1165 K, 3.55-17.8 atm, Ar/N2; 0 too slow, 5 too fast); Fujimoto_1967 (2: 1018-1023 K, 2.45-2.47 atm, Ar; 0 too slow, 2 too fast); Petersen_2003 (2: 1096-1305 K, 1-1 atm, Ar; 2 too slow, 0 too fast); Wang_2003 (2: 1030-1301 K, 4-4 atm, N2; 1 too slow, 1 too fast); Herzler_2009 (1: 1456-1456 K, 0.87-0.87 atm, Ar; 0 too slow, 1 too fast); Pang_2009 (1: 1000-1000 K, 3.65-3.65 atm, Ar; 1 too slow, 0 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)

### Row 34: k0(O2)/k0(Ar) of H + O2 <=> HO2 at 1437 K

Verified range -0.514 to 0.009: a factor of 1.69 on the quantity (wide).

Partners (between the low end point and the high end point; the partners listed cancel together 78 % of the effect, all parameters 77 %):
- row 35 k of H + O2 <=> O + OH at 1000 K: x 0.86, cancels -250 %
- row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K: x 0.89, cancels 190 %
- row 12 k of H + HO2 <=> OH + OH at 1000 K: x 2.05, cancels 58 %
- row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.91, cancels 54 %
- row 31 k0(H2)/k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.87, cancels 49 %
- row 13 k of H + HO2 <=> OH + OH at 1437 K: x 0.50, cancels -28 %
- row 38 k of H2 + O <=> H + OH at 1000 K: x 1.17, cancels 15 %
- row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K: x 0.86, cancels -11 %

Low end -0.514, held by the data and the bounds of other parameters. The point comes from the low walk of row 34 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 16: Herzler_2009 (5: 1010-1456 K, 0.87-14.9 atm, Ar; 2 too slow, 3 too fast); Naumann_2011 (5: 1005-1183 K, 3.36-17.8 atm, Ar/N2; 1 too slow, 4 too fast); Petersen_1996 (2: 1361-1684 K, 64-64 atm, Ar; 1 too slow, 1 too fast); Wang_2003 (2: 1030-1210 K, 4-4 atm, N2; 2 too slow, 0 too fast); Slack_1977 (1: 1024-1024 K, 2-2 atm, N2; 1 too slow, 0 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)
High end 0.009, held by the data and the bounds of other parameters. The point comes from the high walk of row 34 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 13 at its allowed low
- measurements at the edge (|miss| / u >= 0.99): 15: Herzler_2009 (4: 1002-1456 K, 0.87-14.9 atm, Ar; 2 too slow, 2 too fast); Naumann_2011 (3: 1141-1178 K, 14-17.4 atm, Ar; 1 too slow, 2 too fast); Fujimoto_1967 (2: 1018-1023 K, 2.45-2.47 atm, Ar; 0 too slow, 2 too fast); Wang_2003 (2: 1030-1301 K, 4-4 atm, N2; 1 too slow, 1 too fast); Cheng_1984 (1: 1026-1026 K, 1.9-1.9 atm, Ar; 1 too slow, 0 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Petersen_2003 (1: 1096-1096 K, 1-1 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast)

### Row 37: k of H + O2 <=> O + OH at 2554 K

Verified range 28.792 to 29.193: a factor of 1.49 on the quantity.

Partners (between the low end point and the high end point; the partners listed cancel together 84 % of the effect, all parameters 93 %):
- row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K: x 3.31, cancels 172 %
- row 12 k of H + HO2 <=> OH + OH at 1000 K: x 2.67, cancels 103 %
- row 35 k of H + O2 <=> O + OH at 1000 K: x 0.95, cancels -85 %
- row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K: x 1.05, cancels -49 %
- row 34 k0(O2)/k0(Ar) of H + O2 <=> HO2 at 1437 K: x 1.22, cancels -16 %
- row 36 k of H + O2 <=> O + OH at 1437 K: x 0.98, cancels -16 %
- row 33 k0(N2)/k0(Ar) of H + O2 <=> HO2 at 1437 K: x 1.02, cancels -15 %
- row 13 k of H + HO2 <=> OH + OH at 1437 K: x 1.13, cancels 11 %
- row 1 k of H + H2O2 <=> H2 + HO2 at 1437 K: x 0.89, cancels -11 %
- row 38 k of H2 + O <=> H + OH at 1000 K: x 0.92, cancels -11 %

Low end 28.792, held by the data and the bounds of other parameters. The point comes from the low walk of row 37 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 13 at its allowed low
- measurements at the edge (|miss| / u >= 0.99): 17: Naumann_2011 (5: 1052-1183 K, 3.36-17.8 atm, Ar/N2; 1 too slow, 4 too fast); Herzler_2009 (4: 1002-1456 K, 0.87-14.9 atm, Ar; 1 too slow, 3 too fast); Wang_2003 (3: 1030-1301 K, 4-4 atm, N2; 2 too slow, 1 too fast); Fujimoto_1967 (2: 1018-1023 K, 2.45-2.47 atm, Ar; 0 too slow, 2 too fast); Cheng_1984 (1: 1026-1026 K, 1.9-1.9 atm, Ar; 1 too slow, 0 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast)
High end 29.193, held by the data and the bounds of other parameters. The point comes from the high walk of row 37 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 27 at its allowed high, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 15: Herzler_2009 (4: 1002-1094 K, 1.04-14.9 atm, Ar; 2 too slow, 2 too fast); Naumann_2011 (4: 1114-1183 K, 3.36-17.4 atm, Ar; 2 too slow, 2 too fast); Cohen_1986 (1: 1014-1014 K, 0.499-0.499 atm, Ar; 0 too slow, 1 too fast); Fujimoto_1967 (1: 1023-1023 K, 2.47-2.47 atm, Ar; 0 too slow, 1 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Petersen_2003 (1: 1305-1305 K, 1-1 atm, Ar; 1 too slow, 0 too fast); Slack_1977 (1: 1024-1024 K, 2-2 atm, N2; 1 too slow, 0 too fast); Wang_2003 (1: 1301-1301 K, 4-4 atm, N2; 0 too slow, 1 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)

### Row 0: k of H + H2O2 <=> H2 + HO2 at 1000 K

Verified range 28.713 to 29.061: a factor of 1.42 on the quantity.

Partners (between the low end point and the high end point; the partners listed cancel together 92 % of the effect, all parameters 93 %):
- row 12 k of H + HO2 <=> OH + OH at 1000 K: x 0.54, cancels 84 %
- row 35 k of H + O2 <=> O + OH at 1000 K: x 1.05, cancels -66 %
- row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K: x 1.05, cancels 63 %
- row 1 k of H + H2O2 <=> H2 + HO2 at 1437 K: x 0.71, cancels 34 %
- row 13 k of H + HO2 <=> OH + OH at 1437 K: x 0.69, cancels 27 %
- row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.96, cancels -19 %
- row 6 k of H + HO2 <=> H2 + O2 at 1000 K: x 0.56, cancels -17 %
- row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K: x 1.24, cancels -14 %

Low end 28.713, held by the data and the bounds of other parameters. The point comes from the low walk of row 0 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 12 at its allowed high, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 15: Naumann_2011 (6: 1012-1183 K, 3.36-17.3 atm, Ar/N2; 1 too slow, 5 too fast); Herzler_2009 (4: 1018-1456 K, 0.87-16 atm, Ar; 2 too slow, 2 too fast); Wang_2003 (2: 1061-1301 K, 4-4 atm, N2; 1 too slow, 1 too fast); Petersen_1996 (1: 1361-1361 K, 64-64 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Slack_1977 (1: 1004-1004 K, 2-2 atm, N2; 1 too slow, 0 too fast)
High end 29.061, held by its own allowed bound. The point comes from the high walk of row 0 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 0

### Row 35: k of H + O2 <=> O + OH at 1000 K

Verified range 24.677 to 24.875: a factor of 1.22 on the quantity.

Partners (between the low end point and the high end point; the partners listed cancel together 108 % of the effect, all parameters 106 %):
- row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K: x 1.16, cancels 66 %
- row 12 k of H + HO2 <=> OH + OH at 1000 K: x 0.22, cancels 42 %

Low end 24.677, held by the data and the bounds of other parameters. The point comes from the low walk of row 35 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 15: Naumann_2011 (6: 1006-1178 K, 3.55-17.4 atm, Ar/N2; 3 too slow, 3 too fast); Herzler_2009 (3: 1002-1456 K, 0.87-4.09 atm, Ar; 1 too slow, 2 too fast); Petersen_2003 (2: 1096-1305 K, 1-1 atm, Ar; 2 too slow, 0 too fast); Fujimoto_1967 (1: 1023-1023 K, 2.47-2.47 atm, Ar; 0 too slow, 1 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Wang_2003 (1: 1301-1301 K, 4-4 atm, N2; 0 too slow, 1 too fast)
High end 24.875, held by the data and the bounds of other parameters. The point comes from the high walk of row 35 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 18: Naumann_2011 (7: 1005-1183 K, 3.36-17.8 atm, Ar/N2; 2 too slow, 5 too fast); Herzler_2009 (3: 1027-1160 K, 1.04-14.9 atm, Ar; 1 too slow, 2 too fast); Wang_2003 (3: 1030-1210 K, 4-4 atm, N2; 2 too slow, 1 too fast); Fujimoto_1967 (2: 1018-1023 K, 2.45-2.47 atm, Ar; 0 too slow, 2 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)

### Row 31: k0(H2)/k0(Ar) of H + O2 <=> HO2 at 1437 K

Verified range 1.083 to 1.273: a factor of 1.21 on the quantity.

Partners (between the low end point and the high end point; the partners listed cancel together 99 % of the effect, all parameters 83 %):
- row 12 k of H + HO2 <=> OH + OH at 1000 K: x 2.45, cancels 96 %
- row 35 k of H + O2 <=> O + OH at 1000 K: x 1.04, cancels 78 %
- row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K: x 1.04, cancels -57 %
- row 13 k of H + HO2 <=> OH + OH at 1437 K: x 1.90, cancels 35 %
- row 34 k0(O2)/k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.71, cancels 31 %
- row 38 k of H2 + O <=> H + OH at 1000 K: x 0.69, cancels -30 %
- row 0 k of H + H2O2 <=> H2 + HO2 at 1000 K: x 0.82, cancels -29 %
- row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K: x 1.05, cancels -26 %
- row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K: x 1.18, cancels 11 %
- row 1 k of H + H2O2 <=> H2 + HO2 at 1437 K: x 0.80, cancels -10 %

Low end 1.083, held by the data and the bounds of other parameters. The point comes from the low walk of row 31 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 13 at its allowed low, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 15: Naumann_2011 (4: 1060-1178 K, 4.1-17.4 atm, Ar/N2; 1 too slow, 3 too fast); Wang_2003 (3: 1030-1301 K, 4-4 atm, N2; 1 too slow, 2 too fast); Fujimoto_1967 (2: 1018-1023 K, 2.45-2.47 atm, Ar; 0 too slow, 2 too fast); Herzler_2009 (2: 1010-1456 K, 0.87-4.09 atm, Ar; 1 too slow, 1 too fast); Cheng_1984 (1: 1026-1026 K, 1.9-1.9 atm, Ar; 1 too slow, 0 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Petersen_2003 (1: 1096-1096 K, 1-1 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast)
High end 1.273, held by the data. The point comes from the high walk of row 31 (stop: the trust square is smaller than END_TOLERANCE).
- measurements at the edge (|miss| / u >= 0.99): 15: Herzler_2009 (6: 1002-1160 K, 1.04-16 atm, Ar; 3 too slow, 3 too fast); Naumann_2011 (5: 1005-1183 K, 3.36-16.1 atm, Ar/N2; 1 too slow, 4 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Slack_1977 (1: 1024-1024 K, 2-2 atm, N2; 1 too slow, 0 too fast); Wang_2003 (1: 1301-1301 K, 4-4 atm, N2; 0 too slow, 1 too fast)

### Row 26: k0(Ar) of H + O2 <=> HO2 at 1437 K

Verified range 35.020 to 35.202: a factor of 1.20 on the quantity.

Partners (between the low end point and the high end point; the partners listed cancel together 98 % of the effect, all parameters 107 %):
- row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K: x 2.06, cancels 44 %
- row 13 k of H + HO2 <=> OH + OH at 1437 K: x 1.87, cancels 32 %
- row 12 k of H + HO2 <=> OH + OH at 1000 K: x 0.55, cancels -25 %
- row 1 k of H + H2O2 <=> H2 + HO2 at 1437 K: x 1.58, cancels 21 %
- row 34 k0(O2)/k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.69, cancels 13 %
- row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K: x 0.98, cancels 12 %

Low end 35.020, held by the data and the bounds of other parameters. The point comes from the low walk of row 26 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 13 at its allowed low, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 16: Naumann_2011 (5: 1052-1183 K, 3.36-17.4 atm, Ar/N2; 2 too slow, 3 too fast); Herzler_2009 (4: 1002-1094 K, 1.04-14.9 atm, Ar; 2 too slow, 2 too fast); Wang_2003 (3: 1061-1301 K, 4-4 atm, N2; 2 too slow, 1 too fast); Fujimoto_1967 (1: 1023-1023 K, 2.47-2.47 atm, Ar; 0 too slow, 1 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Petersen_2003 (1: 1305-1305 K, 1-1 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast)
High end 35.202, held by the data and the bounds of other parameters. The point comes from the high walk of row 26 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 27 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 18: Naumann_2011 (5: 1052-1183 K, 3.36-17.8 atm, Ar/N2; 1 too slow, 4 too fast); Wang_2003 (4: 1030-1301 K, 4-4 atm, N2; 2 too slow, 2 too fast); Herzler_2009 (3: 1018-1456 K, 0.87-15.4 atm, Ar; 1 too slow, 2 too fast); Cheng_1984 (1: 1026-1026 K, 1.9-1.9 atm, Ar; 1 too slow, 0 too fast); Fujimoto_1967 (1: 1023-1023 K, 2.47-2.47 atm, Ar; 0 too slow, 1 too fast); Pang_2009 (1: 1000-1000 K, 3.65-3.65 atm, Ar; 1 too slow, 0 too fast); Petersen_1996 (1: 1361-1361 K, 64-64 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)

### Row 25: k0(Ar) of H + O2 <=> HO2 at 1000 K

Verified range 35.316 to 35.480: a factor of 1.18 on the quantity.

Partners (between the low end point and the high end point; the partners listed cancel together 79 % of the effect, all parameters 92 %):
- row 35 k of H + O2 <=> O + OH at 1000 K: x 1.18, cancels 107 %
- row 12 k of H + HO2 <=> OH + OH at 1000 K: x 0.51, cancels -25 %
- row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K: x 0.47, cancels -17 %
- row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.92, cancels 13 %

Low end 35.316, held by the data and the bounds of other parameters. The point comes from the low walk of row 25 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 16: Naumann_2011 (5: 1006-1178 K, 3.55-17.4 atm, Ar; 2 too slow, 3 too fast); Herzler_2009 (3: 1002-1456 K, 0.87-14.9 atm, Ar; 1 too slow, 2 too fast); Wang_2003 (3: 1030-1301 K, 4-4 atm, N2; 1 too slow, 2 too fast); Petersen_2003 (2: 1096-1305 K, 1-1 atm, Ar; 2 too slow, 0 too fast); Cheng_1984 (1: 1026-1026 K, 1.9-1.9 atm, Ar; 1 too slow, 0 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast)
High end 35.480, held by the data and the bounds of other parameters. The point comes from the high walk of row 25 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 13 at its allowed low, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 16: Herzler_2009 (5: 1010-1456 K, 0.87-14.9 atm, Ar; 2 too slow, 3 too fast); Naumann_2011 (4: 1052-1183 K, 3.36-17.8 atm, Ar/N2; 1 too slow, 3 too fast); Fujimoto_1967 (2: 1018-1023 K, 2.45-2.47 atm, Ar; 0 too slow, 2 too fast); Wang_2003 (2: 1030-1210 K, 4-4 atm, N2; 2 too slow, 0 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)

### Row 32: k0(H2O)/k0(Ar) of H + O2 <=> HO2 at 1437 K

Verified range 3.334 to 3.434: a factor of 1.11 on the quantity.

Partners (between the low end point and the high end point; the partners listed cancel together 119 % of the effect, all parameters 116 %):
- row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.87, cancels 139 %
- row 1 k of H + H2O2 <=> H2 + HO2 at 1437 K: x 1.86, cancels 65 %
- row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K: x 0.51, cancels -56 %
- row 13 k of H + HO2 <=> OH + OH at 1437 K: x 0.60, cancels -37 %
- row 35 k of H + O2 <=> O + OH at 1000 K: x 1.06, cancels 21 %
- row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K: x 1.04, cancels -13 %

Low end 3.334, held by the data and the bounds of other parameters. The point comes from the low walk of row 32 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 12 at its allowed high, row 27 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 15: Naumann_2011 (4: 1005-1223 K, 3.55-16 atm, Ar/N2; 1 too slow, 3 too fast); Wang_2003 (4: 1061-1301 K, 4-9.5 atm, N2; 3 too slow, 1 too fast); Herzler_2009 (2: 1010-1456 K, 0.87-4.09 atm, Ar; 1 too slow, 1 too fast); Fujimoto_1967 (1: 1023-1023 K, 2.47-2.47 atm, Ar; 0 too slow, 1 too fast); Petersen_1996 (1: 1361-1361 K, 64-64 atm, Ar; 1 too slow, 0 too fast); Petersen_2003 (1: 1305-1305 K, 1-1 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)
High end 3.434, held by the data and the bounds of other parameters. The point comes from the high walk of row 32 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 13 at its allowed low
- measurements at the edge (|miss| / u >= 0.99): 15: Herzler_2009 (5: 1002-1160 K, 3.95-15.4 atm, Ar; 3 too slow, 2 too fast); Naumann_2011 (4: 1060-1183 K, 3.36-16.1 atm, Ar/N2; 1 too slow, 3 too fast); Petersen_1996 (2: 1314-1684 K, 64-64 atm, Ar; 0 too slow, 2 too fast); Wang_2003 (2: 1030-1210 K, 4-4 atm, N2; 2 too slow, 0 too fast); Cheng_1984 (1: 1026-1026 K, 1.9-1.9 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast)

### Row 33: k0(N2)/k0(Ar) of H + O2 <=> HO2 at 1437 K

Verified range 0.464 to 0.520: a factor of 1.06 on the quantity.

Partners (between the low end point and the high end point; the partners listed cancel together 41 % of the effect, all parameters 40 %):
- row 35 k of H + O2 <=> O + OH at 1000 K: x 0.95, cancels -78 %
- row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K: x 0.95, cancels 67 %
- row 12 k of H + HO2 <=> OH + OH at 1000 K: x 1.61, cancels 39 %
- row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K: x 1.42, cancels 38 %
- row 13 k of H + HO2 <=> OH + OH at 1437 K: x 0.62, cancels -35 %
- row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.97, cancels 25 %
- row 34 k0(O2)/k0(Ar) of H + O2 <=> HO2 at 1437 K: x 1.37, cancels -14 %

Low end 0.464, held by the data and the bounds of other parameters. The point comes from the low walk of row 33 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 14: Herzler_2009 (4: 1010-1456 K, 0.87-14.9 atm, Ar; 2 too slow, 2 too fast); Naumann_2011 (4: 1005-1183 K, 3.36-15.4 atm, Ar/N2; 1 too slow, 3 too fast); Petersen_1996 (2: 1361-1684 K, 64-64 atm, Ar; 1 too slow, 1 too fast); Fujimoto_1967 (1: 1023-1023 K, 2.47-2.47 atm, Ar; 0 too slow, 1 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Wang_2003 (1: 1301-1301 K, 4-4 atm, N2; 0 too slow, 1 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)
High end 0.520, held by the data. The point comes from the high walk of row 33 (stop: the trust square is smaller than END_TOLERANCE).
- measurements at the edge (|miss| / u >= 0.99): 13: Naumann_2011 (3: 1052-1141 K, 4.09-16.1 atm, Ar/N2; 1 too slow, 2 too fast); Wang_2003 (3: 1030-1301 K, 4-4 atm, N2; 2 too slow, 1 too fast); Herzler_2009 (2: 1002-1456 K, 0.87-3.95 atm, Ar; 0 too slow, 2 too fast); Cheng_1984 (1: 1026-1026 K, 1.9-1.9 atm, Ar; 1 too slow, 0 too fast); Fujimoto_1967 (1: 1023-1023 K, 2.47-2.47 atm, Ar; 0 too slow, 1 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Slack_1977 (1: 1024-1024 K, 2-2 atm, N2; 1 too slow, 0 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)

### Row 36: k of H + O2 <=> O + OH at 1437 K

Verified range 27.237 to 27.264: a factor of 1.03 on the quantity.

Partners (between the low end point and the high end point; the partners listed cancel together 124 % of the effect, all parameters 131 %):
- row 27 k0(Ar) of H + O2 <=> HO2 at 2554 K: x 0.41, cancels 235 %
- row 13 k of H + HO2 <=> OH + OH at 1437 K: x 0.54, cancels 154 %
- row 35 k of H + O2 <=> O + OH at 1000 K: x 1.05, cancels -128 %
- row 12 k of H + HO2 <=> OH + OH at 1000 K: x 0.54, cancels 113 %
- row 26 k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.96, cancels -94 %
- row 37 k of H + O2 <=> O + OH at 2554 K: x 0.76, cancels -65 %
- row 1 k of H + H2O2 <=> H2 + HO2 at 1437 K: x 1.31, cancels -54 %
- row 25 k0(Ar) of H + O2 <=> HO2 at 1000 K: x 1.02, cancels 39 %
- row 34 k0(O2)/k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.83, cancels -30 %
- row 38 k of H2 + O <=> H + OH at 1000 K: x 1.12, cancels -22 %
- row 6 k of H + HO2 <=> H2 + O2 at 1000 K: x 0.19, cancels -12 %
- row 31 k0(H2)/k0(Ar) of H + O2 <=> HO2 at 1437 K: x 0.98, cancels -12 %

Low end 27.237, held by the data and the bounds of other parameters. The point comes from the low walk of row 36 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 15: Herzler_2009 (4: 1010-1160 K, 1.04-14.9 atm, Ar; 2 too slow, 2 too fast); Naumann_2011 (4: 1060-1183 K, 3.36-17.4 atm, Ar/N2; 2 too slow, 2 too fast); Wang_2003 (2: 1030-1301 K, 4-4 atm, N2; 1 too slow, 1 too fast); Cohen_1986 (1: 1014-1014 K, 0.499-0.499 atm, Ar; 0 too slow, 1 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Petersen_2003 (1: 1305-1305 K, 1-1 atm, Ar; 1 too slow, 0 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Slack_1977 (1: 1024-1024 K, 2-2 atm, N2; 1 too slow, 0 too fast)
High end 27.264, held by the data and the bounds of other parameters. The point comes from the high walk of row 36 (stop: the trust square is smaller than END_TOLERANCE).
- other parameters at an allowed limit: row 0 at its allowed high, row 13 at its allowed low, row 67 at its allowed high
- measurements at the edge (|miss| / u >= 0.99): 14: Herzler_2009 (4: 1002-1456 K, 0.87-14.9 atm, Ar; 1 too slow, 3 too fast); Naumann_2011 (4: 1052-1183 K, 3.36-17.8 atm, Ar/N2; 1 too slow, 3 too fast); Wang_2003 (3: 1030-1301 K, 4-4 atm, N2; 2 too slow, 1 too fast); Petersen_1996 (1: 1684-1684 K, 64-64 atm, Ar; 0 too slow, 1 too fast); Schott_1958 (1: 1670-1670 K, 0.75-0.75 atm, Ar; 1 too slow, 0 too fast); Zhang_2012 (1: 1267-1267 K, 19.7-19.7 atm, Ar; 1 too slow, 0 too fast)
