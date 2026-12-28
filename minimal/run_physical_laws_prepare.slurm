#!/bin/bash
#SBATCH --job-name=k-ranges-laws-prepare
#SBATCH --partition=west
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=minimal-%x-%j.out
# Step 4 of a physical run with the laws (minimal/jobs/<run>_prepare.yaml), once for all mechanisms. The variable
# K_RANGES_RUN names the run: physical_laws (the default) or physical_a4. The results go to results_<run>/.
#
# Steps 1 to 3 do not depend on the settings of this run. Before step 4, this script copies their files from
# K_RANGES_STEPS_FROM (default results/) to results_<run>/ (only the files that results_<run>/ does not have yet).
# After step 4, it runs two checks: the rate network (checks/check_rate_network.py) and the laws (checks/check_laws.py).
# The job fails when a check fails, and the jobs of the mechanisms do not start.
#
# Go to the folder k_ranges, then:  sbatch minimal/run_physical_laws_prepare.slurm   (or minimal/submit_physical_laws.sh)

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

RUN="${K_RANGES_RUN:-physical_laws}"
FROM="${K_RANGES_STEPS_FROM:-results}"
TO="results_${RUN}"
mkdir -p "$TO"
for item in measurements.csv left_out_points.csv available_experiments.csv core thermo; do
    if [[ ! -e "$FROM/$item" ]]; then
        echo "$FROM/$item does not exist: run steps 1 to 3 into $FROM/ first." >&2
        exit 1
    fi
    if [[ ! -e "$TO/$item" ]]; then
        cp -R "$FROM/$item" "$TO/$item"
        echo "copied $FROM/$item to $TO/"
    fi
done

K_RANGES_JOB="$PWD/minimal/jobs/${RUN}_prepare.yaml"
if [[ ! -f "$K_RANGES_JOB" ]]; then
    echo "$K_RANGES_JOB does not exist: K_RANGES_RUN is $RUN." >&2
    exit 1
fi
export K_RANGES_JOB
echo "job ${SLURM_JOB_ID:-local} on ${SLURM_JOB_NODELIST:-$(hostname)}; job file: $K_RANGES_JOB"
python -u -m minimal.run "$K_RANGES_JOB"
python -u -m checks.check_rate_network
python -u -m checks.check_laws
