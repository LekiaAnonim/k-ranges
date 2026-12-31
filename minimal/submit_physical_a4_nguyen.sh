#!/bin/bash
# Submit the physical run with law A4 and the two H + H2O2 theory studies of Nguyen et al. 2025 in the rate network
# (minimal/jobs/physical_a4_nguyen*.yaml): step 4 once (minimal/run_physical_laws_prepare.slurm), then steps 6 to 9.2
# for each mechanism (minimal/run_physical_laws_mpi.slurm). The jobs of the mechanisms start only when step 4 and its
# checks end without an error (--dependency=afterok). The results go to results_physical_a4_nguyen/.
#
# Steps 1 to 3 do not depend on the settings of this run: step 4 copies their files from results_physical_a4/. The
# walks begin at the start point of this run, not at points of an earlier run, because the active parameters differ.
#
# The partitions, layouts and time limits are those of the A4 run (minimal/submit_physical_a4.sh). This run has more
# active parameters (21, 19 and 19 instead of 18, 18 and 15), thus more walks. A job that comes near its time limit
# submits its continuation (minimal/run_physical_laws_mpi.slurm), at most K_RANGES_MOST_RESUBMITS times (default 5).
# To change a value, set the variable before the command, for example:
#   GLARBORG_PARTITION=short GLARBORG_TIME=2-00:00:00 bash minimal/submit_physical_a4_nguyen.sh
#
# Go to the folder k_ranges, then:  bash minimal/submit_physical_a4_nguyen.sh
set -euo pipefail
cd "$(dirname "$0")/.."

export K_RANGES_RUN=physical_a4_nguyen
export K_RANGES_STEPS_FROM=results_physical_a4
for item in measurements.csv left_out_points.csv available_experiments.csv core thermo; do
    if [[ ! -e "$K_RANGES_STEPS_FROM/$item" ]]; then
        echo "$K_RANGES_STEPS_FROM/$item does not exist: this run needs the files of steps 1 to 3 of the A4 run." >&2
        exit 1
    fi
done
if [[ -e "results_${K_RANGES_RUN}/parameters/parameters.csv" ]]; then
    echo "results_${K_RANGES_RUN}/ has a step 4 already: move it away before a new submission." >&2
    exit 1
fi

PREPARE_PARTITION="${PREPARE_PARTITION:-short}"
PREPARE_TIME="${PREPARE_TIME:-01:00:00}"
GRI_PARTITION="${GRI_PARTITION:-short}"
GRI_TIME="${GRI_TIME:-16:00:00}"
BURKE_PARTITION="${BURKE_PARTITION:-short}"
BURKE_TIME="${BURKE_TIME:-1-00:00:00}"
GLARBORG_PARTITION="${GLARBORG_PARTITION:-west}"
GLARBORG_TIME="${GLARBORG_TIME:-3-00:00:00}"

prepare=$(sbatch --parsable --job-name=k-ranges-nguyen-prepare --partition="$PREPARE_PARTITION" --time="$PREPARE_TIME" \
    minimal/run_physical_laws_prepare.slurm)
echo "step 4: job $prepare on $PREPARE_PARTITION, time limit $PREPARE_TIME"

submit_mechanism() {
    local mechanism="$1" partition="$2" limit="$3" job layout=()
    if [[ "$partition" == short ]]; then
        layout=(--nodes=2 --ntasks-per-node=30 --mem=100G)
    fi
    job=$(sbatch --parsable --job-name=k-ranges-nguyen --partition="$partition" --time="$limit" \
        ${layout[@]+"${layout[@]}"} --dependency=afterok:"$prepare" minimal/run_physical_laws_mpi.slurm "$mechanism")
    echo "$mechanism: job $job on $partition${layout[*]+ ${layout[*]}}, time limit $limit (starts after job $prepare)"
}
submit_mechanism "GRI-Mech 3.0" "$GRI_PARTITION" "$GRI_TIME"
submit_mechanism "Burke H2" "$BURKE_PARTITION" "$BURKE_TIME"
submit_mechanism "Glarborg 2018" "$GLARBORG_PARTITION" "$GLARBORG_TIME"
