#!/bin/bash
#SBATCH --job-name=k-ranges-physical-prepare
#SBATCH --partition=west
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=minimal-%x-%j.out
# Step 4 of the physical run (minimal/jobs/physical_prepare.yaml), once for all mechanisms.
#
# Steps 1 to 3 and 6 do not depend on the allowed ranges. Before step 4, this script copies their files from results/
# to results_physical/ (only the files that results_physical/ does not have yet). After step 4, it runs the check of
# the rate network (checks/check_rate_network.py); the job fails when the check fails, and the jobs of the mechanisms
# do not start.
#
# Go to the folder k_ranges, then:  sbatch minimal/run_physical_prepare.slurm   (or minimal/submit_physical.sh)

set -euo pipefail
unset PYTHONPATH
export PYTHONNOUSERSITE=1
source /projects/westgroup/lekia.p/miniforge3/etc/profile.d/conda.sh
conda activate ratecamp
which python

# sbatch runs a copy of this file, thus the folder k_ranges comes from the folder of the submission.
cd "${SLURM_SUBMIT_DIR:-$PWD}"
if [[ ! -f minimal/run.py || ! -f minimal/core.py ]]; then
    echo "Submit this script from the folder k_ranges (now: $PWD)." >&2
    exit 1
fi

FROM=results
TO=results_physical
mkdir -p "$TO"
for item in measurements.csv left_out_points.csv available_experiments.csv core thermo fit_test; do
    if [[ ! -e "$FROM/$item" ]]; then
        echo "$FROM/$item does not exist: run steps 1 to 3 and 6 into results/ first." >&2
        exit 1
    fi
    if [[ ! -e "$TO/$item" ]]; then
        cp -R "$FROM/$item" "$TO/$item"
        echo "copied $FROM/$item to $TO/"
    fi
done

K_RANGES_JOB="$PWD/minimal/jobs/physical_prepare.yaml"
export K_RANGES_JOB
echo "job ${SLURM_JOB_ID:-local} on ${SLURM_JOB_NODELIST:-$(hostname)}; job file: $K_RANGES_JOB"
python -u -m minimal.run "$K_RANGES_JOB"
python -u -m checks.check_rate_network
