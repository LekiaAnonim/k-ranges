# ReSpecTh files of direct rate constants for the rate network

These are the ReSpecTh v2.5 files of direct rate constants (k*.xml experiments, t*.xml theory) whose reaction is a key
of the k_ranges cores (results/core/reactions.csv). They are copies, without changes, from
`Prometheus/ReSpecTh/direct_xmls_v2.5` (443 files), made on 2026-12-18. `files.csv` lists each file with its key, its
direction (1 as the key, -1 in reverse) and its value: k (60 files), the low-pressure limit k0 (11 files), or k at the
pressure of the measurement (9 files, which the network skips until part 2).

The rate network (minimal/rate_network.py) reads this folder (job key `parameters.respecth_folder`). Corrections to
these files go into `data/rate_network.yaml` (section `respecth`), not into the files. When the cores get new keys,
copy the matching files again from the full ReSpecTh folder.
