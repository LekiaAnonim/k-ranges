#!/bin/bash
# Submit the whole run with the H + H2O2 theory studies of Nguyen et al. 2025 with one command. This script runs
# minimal/submit_physical_a4_nguyen.sh (step 4, then steps 6 to 9.2 for each mechanism) with K_RANGES_CHAIN=1. Each
# mechanism then goes on by itself, in its own chain of jobs:
#   1. the job of steps 6 to 9.2 (minimal/run_physical_laws_mpi.slurm). When the run ends without an error, the job
#      submits
#   2. the job of the shared measurements of the same mechanism (minimal/submit_shared_a4.sh with the mechanism, thus
#      minimal/run_shared_a4_mpi.slurm with its partition and time limit). When its four stages end without an error,
#      this job submits
#   3. the job of the end holders of the same mechanism (minimal/run_end_holders_mpi.slurm with
#      minimal/jobs/end_holders_a4_nguyen_mpi.yaml).
# A job that comes near its time limit submits its continuation, and the continuation carries the chain on. When a job
# ends with an error, the chain of its mechanism stops there; the chains of the other mechanisms go on. sbatch passes
# the environment to each job, thus every job of a chain has K_RANGES_RUN=physical_a4_nguyen and K_RANGES_CHAIN=1.
# The variables of minimal/submit_physical_a4_nguyen.sh and minimal/submit_shared_a4.sh (partitions, time limits,
# K_RANGES_SAMPLES, K_RANGES_BEST) work here too.
#
# Go to the folder k_ranges, then:  bash minimal/submit_all_a4_nguyen.sh
set -euo pipefail
cd "$(dirname "$0")/.."
export K_RANGES_CHAIN=1
bash minimal/submit_physical_a4_nguyen.sh
echo "the chain is on: each mechanism submits its shared-measurement job and then its end-holder job by itself"
