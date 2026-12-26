#!/bin/bash
# Submit the physical run with the laws: step 4 once (minimal/run_physical_laws_prepare.slurm), then steps 6 to 9 for
# each mechanism (minimal/run_physical_laws_mpi.slurm). The jobs of the mechanisms start only when step 4 and its checks
# end without an error (--dependency=afterok).
#
# Each job has its own partition and time limit, so that the three mechanism jobs can run at the same time on different
# partitions. The defaults come from the earlier physical run on 3 nodes x 20 ranks (results_physical/), which took
# 7.7 h for GRI-Mech 3.0, 10.8 h for Burke H2 and 20.1 h for Glarborg 2018, plus a margin of about 50 % for the loop of
# the laws. A job that comes near its time limit submits its continuation (minimal/run_physical_laws_mpi.slurm).
# The partition short allows 2 nodes for each job, thus a mechanism job on short has 2 nodes x 30 ranks (the same 60
# ranks as 3 x 20) and 100 GB on each node. In the earlier run, the largest memory of one task (sacct MaxRSS) was 2.8 GB;
# 100 GB holds 30 ranks even if each rank needs this much.
# To change a value, set the variable before the command, for example:
#   GLARBORG_PARTITION=west GLARBORG_TIME=3-00:00:00 bash minimal/submit_physical_laws.sh
#
# Go to the folder k_ranges, then:  bash minimal/submit_physical_laws.sh
set -euo pipefail
cd "$(dirname "$0")/.."

PREPARE_PARTITION="${PREPARE_PARTITION:-short}"
PREPARE_TIME="${PREPARE_TIME:-00:30:00}"
GRI_PARTITION="${GRI_PARTITION:-short}"
GRI_TIME="${GRI_TIME:-12:00:00}"
BURKE_PARTITION="${BURKE_PARTITION:-short}"
BURKE_TIME="${BURKE_TIME:-16:00:00}"
GLARBORG_PARTITION="${GLARBORG_PARTITION:-short}"
GLARBORG_TIME="${GLARBORG_TIME:-2-00:00:00}"

prepare=$(sbatch --parsable --partition="$PREPARE_PARTITION" --time="$PREPARE_TIME" minimal/run_physical_laws_prepare.slurm)
echo "step 4: job $prepare on $PREPARE_PARTITION, time limit $PREPARE_TIME"

submit_mechanism() {
    local mechanism="$1" partition="$2" limit="$3" job layout=()
    if [[ "$partition" == short ]]; then
        layout=(--nodes=2 --ntasks-per-node=30 --mem=100G)
    fi
    job=$(sbatch --parsable --partition="$partition" --time="$limit" ${layout[@]+"${layout[@]}"} \
        --dependency=afterok:"$prepare" minimal/run_physical_laws_mpi.slurm "$mechanism")
    echo "$mechanism: job $job on $partition${layout[*]+ ${layout[*]}}, time limit $limit (starts after job $prepare)"
}
submit_mechanism "GRI-Mech 3.0" "$GRI_PARTITION" "$GRI_TIME"
submit_mechanism "Burke H2" "$BURKE_PARTITION" "$BURKE_TIME"
submit_mechanism "Glarborg 2018" "$GLARBORG_PARTITION" "$GLARBORG_TIME"
