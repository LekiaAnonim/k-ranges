#!/bin/bash
# Submit the physical run with the strong-collision limit (law A4) and the widening (minimal/jobs/physical_a4*.yaml):
# step 4 once (minimal/run_physical_laws_prepare.slurm), then steps 6 to 9.2 for each mechanism
# (minimal/run_physical_laws_mpi.slurm). The jobs of the mechanisms start only when step 4 and its checks end without
# an error (--dependency=afterok). The results go to results_physical_a4/.
#
# Steps 1 to 3 do not depend on the settings of this run: step 4 copies their files from results_physical_laws/.
# A walk can begin at the start point or the corners of results_physical_laws/minimal when the point satisfies the new
# laws and fits the new group (walk.seed_from).
#
# Each job has its own partition and time limit. The defaults come from the physical run with the laws on 2 nodes x 30
# ranks (results_physical_laws/), in which the walks to the corners took 6.2 h, 6.2 h and 10.2 h, plus room for the
# widening, which continues the walks whose limits moved. A job that comes near its time limit submits its continuation
# (minimal/run_physical_laws_mpi.slurm), at most K_RANGES_MOST_RESUBMITS times (default 5). On the partition short a
# mechanism job has 2 nodes x 30 ranks and 100 GB on each node. On the partition west a job has the layout of
# minimal/run_physical_laws_mpi.slurm (3 nodes x 20 ranks, 80 GB on each node). Glarborg 2018 has the longest walks,
# thus it runs on west, which allows 3 days.
# To change a value, set the variable before the command, for example:
#   GLARBORG_PARTITION=short GLARBORG_TIME=2-00:00:00 bash minimal/submit_physical_a4.sh
#
# Go to the folder k_ranges, then:  bash minimal/submit_physical_a4.sh
set -euo pipefail
cd "$(dirname "$0")/.."

export K_RANGES_RUN=physical_a4
export K_RANGES_STEPS_FROM=results_physical_laws
for item in measurements.csv left_out_points.csv available_experiments.csv core thermo minimal; do
    if [[ ! -e "$K_RANGES_STEPS_FROM/$item" ]]; then
        echo "$K_RANGES_STEPS_FROM/$item does not exist: this run needs the files of the physical run with the laws." >&2
        exit 1
    fi
done

PREPARE_PARTITION="${PREPARE_PARTITION:-short}"
PREPARE_TIME="${PREPARE_TIME:-01:00:00}"
GRI_PARTITION="${GRI_PARTITION:-short}"
GRI_TIME="${GRI_TIME:-16:00:00}"
BURKE_PARTITION="${BURKE_PARTITION:-short}"
BURKE_TIME="${BURKE_TIME:-1-00:00:00}"
GLARBORG_PARTITION="${GLARBORG_PARTITION:-west}"
GLARBORG_TIME="${GLARBORG_TIME:-3-00:00:00}"

prepare=$(sbatch --parsable --job-name=k-ranges-a4-prepare --partition="$PREPARE_PARTITION" --time="$PREPARE_TIME" \
    minimal/run_physical_laws_prepare.slurm)
echo "step 4: job $prepare on $PREPARE_PARTITION, time limit $PREPARE_TIME"

submit_mechanism() {
    local mechanism="$1" partition="$2" limit="$3" job layout=()
    if [[ "$partition" == short ]]; then
        layout=(--nodes=2 --ntasks-per-node=30 --mem=100G)
    fi
    job=$(sbatch --parsable --job-name=k-ranges-a4 --partition="$partition" --time="$limit" \
        ${layout[@]+"${layout[@]}"} --dependency=afterok:"$prepare" minimal/run_physical_laws_mpi.slurm "$mechanism")
    echo "$mechanism: job $job on $partition${layout[*]+ ${layout[*]}}, time limit $limit (starts after job $prepare)"
}
submit_mechanism "GRI-Mech 3.0" "$GRI_PARTITION" "$GRI_TIME"
submit_mechanism "Burke H2" "$BURKE_PARTITION" "$BURKE_TIME"
submit_mechanism "Glarborg 2018" "$GLARBORG_PARTITION" "$GLARBORG_TIME"
