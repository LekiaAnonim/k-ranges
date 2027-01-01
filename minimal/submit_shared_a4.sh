#!/bin/bash
# Submit the verified ranges of the shared measurements of the three mechanisms in a physical run with law A4
# (minimal/run_shared_a4_mpi.slurm): the group search from many starts, the test of the shared measurements, the group
# file and the walks with the widening. K_RANGES_RUN names the run: physical_a4 (the default) or physical_a4_nguyen.
# Each job needs results_<run>/minimal/ of a run that is complete (steps 8.1 to 9.2).
#
# Each job has its own partition and time limit. A job that comes near its time limit submits its continuation, which
# skips the stages that are done. On the partition short a job has 2 nodes x 30 ranks and 100 GB on each node. On the
# partition west a job has the layout of minimal/run_shared_a4_mpi.slurm (3 nodes x 20 ranks, 80 GB on each node).
# Glarborg 2018 had the longest walks of the run with law A4 (29 h), thus it runs on west, which allows 3 days.
# To change a value, set the variable before the command, for example:
#   BURKE_PARTITION=west BURKE_TIME=3-00:00:00 bash minimal/submit_shared_a4.sh
# For the run with the H + H2O2 theory studies:
#   K_RANGES_RUN=physical_a4_nguyen bash minimal/submit_shared_a4.sh
# K_RANGES_SAMPLES and K_RANGES_BEST (defaults 64 and 4) set the starts of the group search from many starts.
#
# To submit the jobs of some mechanisms only, give them as arguments:
#   K_RANGES_RUN=physical_a4_nguyen bash minimal/submit_shared_a4.sh "Burke H2"
#
# Go to the folder k_ranges, then:  bash minimal/submit_shared_a4.sh
set -euo pipefail
cd "$(dirname "$0")/.."
# sbatch passes the environment to the jobs, thus each job reads the run name
export K_RANGES_RUN="${K_RANGES_RUN:-physical_a4}"
echo "run: $K_RANGES_RUN"

GRI_PARTITION="${GRI_PARTITION:-short}"
GRI_TIME="${GRI_TIME:-1-00:00:00}"
BURKE_PARTITION="${BURKE_PARTITION:-short}"
BURKE_TIME="${BURKE_TIME:-1-00:00:00}"
GLARBORG_PARTITION="${GLARBORG_PARTITION:-west}"
GLARBORG_TIME="${GLARBORG_TIME:-3-00:00:00}"

submit_mechanism() {
    local mechanism="$1" partition="$2" limit="$3" job layout=()
    if [[ "$partition" == short ]]; then
        layout=(--nodes=2 --ntasks-per-node=30 --mem=100G)
    fi
    job=$(sbatch --parsable --job-name=k-ranges-shared --partition="$partition" --time="$limit" \
        ${layout[@]+"${layout[@]}"} minimal/run_shared_a4_mpi.slurm "$mechanism")
    echo "$mechanism: job $job on $partition${layout[*]+ ${layout[*]}}, time limit $limit"
}
MECHANISMS=("$@")
if (( ${#MECHANISMS[@]} == 0 )); then
    MECHANISMS=("GRI-Mech 3.0" "Burke H2" "Glarborg 2018")
fi
for mechanism in "${MECHANISMS[@]}"; do
    case "$mechanism" in
        "GRI-Mech 3.0")  submit_mechanism "$mechanism" "$GRI_PARTITION" "$GRI_TIME" ;;
        "Burke H2")      submit_mechanism "$mechanism" "$BURKE_PARTITION" "$BURKE_TIME" ;;
        "Glarborg 2018") submit_mechanism "$mechanism" "$GLARBORG_PARTITION" "$GLARBORG_TIME" ;;
        *) echo "unknown mechanism: $mechanism" >&2; exit 1 ;;
    esac
done
