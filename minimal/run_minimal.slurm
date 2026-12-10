#!/bin/bash
#SBATCH --job-name=k-ranges-minimal
#SBATCH --partition=west
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
#SBATCH --output=minimal-%x-%j.out
# fit_test.WORKERS runs one simulation process on each core of --cpus-per-task.
# Add the partition of your cluster here, for example:  #SBATCH --partition=short
#
# Submits minimal/run.py with one job file. The job file defines the job: the study (system, mechanisms,
# experiments), the steps, the folder of the results and the settings of each step (minimal/jobs/hydrogen.yaml has
# every key). Step 7 alone costs about 187,000
# simulations for each mechanism.
# Activate the Python environment (ratecamp), go to the folder k_ranges, then for example:
#   sbatch minimal/run_minimal.slurm minimal/jobs/hydrogen.yaml            steps 1 to 10, every mechanism
#   sbatch minimal/run_minimal.slurm minimal/jobs/gri_from_step_8.yaml     steps 8 to 10, GRI-Mech 3.0
# PYTHON=/path/to/python sets the Python of the environment (default: python on the PATH).

set -euo pipefail

# sbatch runs a copy of this file, thus the folder k_ranges comes from the folder of the submission.
cd "${SLURM_SUBMIT_DIR:-$PWD}"
if [[ ! -f minimal/run.py || ! -f minimal/core.py ]]; then
    echo "Submit this script from the folder k_ranges (now: $PWD)." >&2
    exit 1
fi

if [[ $# -ne 1 || ! -f "$1" ]]; then
    echo "Give one job file, relative to k_ranges, for example: sbatch minimal/run_minimal.slurm minimal/jobs/hydrogen.yaml" >&2
    exit 1
fi

PYTHON="${PYTHON:-python}"
echo "job ${SLURM_JOB_ID:-local} on $(hostname); cores for the job: ${SLURM_CPUS_PER_TASK:-all}"
echo "python: $(command -v "$PYTHON")"
"$PYTHON" -m minimal.run "$1"
