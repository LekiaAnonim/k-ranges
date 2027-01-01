#!/bin/bash
#SBATCH --job-name=k-ranges-shared
#SBATCH --partition=west
#SBATCH --nodes=3
#SBATCH --ntasks-per-node=20
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=3-00:00:00
#SBATCH --output=minimal-%x-%j.out
#SBATCH --signal=B:USR1@900
# The verified ranges of the shared measurements of one mechanism in a physical run with law A4. The variable
# K_RANGES_RUN names the run: physical_a4 (the default; results_physical_a4/) or physical_a4_nguyen (the run with the
# H + H2O2 theory studies; results_physical_a4_nguyen/). Below, <results> is results_<run> and <tag> is the run name
# without "physical_" (a4 or a4_nguyen). The job has four stages; each stage runs over the MPI ranks of the job, and a stage whose result exists is not run again:
#   1. the group search from many starts (minimal/multi_start_group.py), with K_RANGES_SAMPLES quasi-random starts
#      (default 64) and K_RANGES_BEST of them searched (default 4), as in the test on the laptop. The result is
#      <results>/minimal/<mechanism>_multi_start_group.csv;
#   2. the test of the shared measurements (minimal/shared_measurements.py). The result is
#      <results>/minimal/<mechanism>_shared_measurements.csv;
#   3. the group file of the shared measurements (minimal/shared_group.py), in <results>/minimal_shared/;
#   4. the walk to the corners, the verified ranges and the widening (steps 8.2 to 9.2 of minimal/run.py) for the
#      shared measurements, in <results>/minimal_shared/.
# The job files are minimal/jobs/shared_<tag>_<mechanism>_mpi.yaml (stages 1 and 2) and
# minimal/jobs/shared_<tag>_<mechanism>_walk_mpi.yaml (stages 3 and 4).
# Slurm sends the signal USR1 to this script 15 minutes before the time limit (--signal). The script then submits a
# job that runs this script again for the same mechanism on the same partition, with the same time limit and layout,
# when this job ends (--dependency=afterany). The stages that are done are not run again. Stage 1 cannot continue from
# the middle: when the time limit stops it, it runs again from its start. Stage 2 writes its progress after each test
# (<mechanism>_shared_measurements_progress.npz) and continues from there. In stage 4, the walk files that are
# complete are kept. When the job ends before the time limit, the script cancels the continuation job.
# K_RANGES_MOST_RESUBMITS (default 5) limits the number of continuation jobs in a chain.
#
# Go to the folder k_ranges, then (or minimal/submit_shared_a4.sh for all three):
#   sbatch minimal/run_shared_a4_mpi.slurm "GRI-Mech 3.0"
# For the run with the H + H2O2 theory studies:
#   K_RANGES_RUN=physical_a4_nguyen sbatch minimal/run_shared_a4_mpi.slurm "GRI-Mech 3.0"
# On the partition short, which allows 2 nodes:
#   sbatch --partition=short --nodes=2 --ntasks-per-node=30 --mem=100G --time=1-00:00:00 \
#       minimal/run_shared_a4_mpi.slurm "Burke H2"
# MPI_LAUNCH sets the command that starts the ranks (default: mpirun, using the Slurm allocation).

set -euo pipefail
module load OpenMPI/4.1.6
export SLURM_EXPORT_ENV=ALL

unset PYTHONPATH
export PYTHONNOUSERSITE=1
export PYTHON=/projects/westgroup/lekia.p/miniforge3/envs/ratecamp/bin/python

source /projects/westgroup/lekia.p/miniforge3/etc/profile.d/conda.sh
conda activate ratecamp

which python
python -c 'import mpi4py; from mpi4py import MPI; print(MPI.Get_library_version())'

# sbatch runs a copy of this file, thus the folder k_ranges comes from the folder of the submission.
cd "${SLURM_SUBMIT_DIR:-$PWD}"
if [[ ! -f minimal/run.py || ! -f minimal/core.py ]]; then
    echo "Submit this script from the folder k_ranges (now: $PWD)." >&2
    exit 1
fi

MECHANISM="${1:-}"
case "$MECHANISM" in
    "GRI-Mech 3.0")  KEY=gri;      STEM=GRI-Mech_3.0 ;;
    "Burke H2")      KEY=burke;    STEM=Burke_H2 ;;
    "Glarborg 2018") KEY=glarborg; STEM=Glarborg_2018 ;;
    *) echo "Give one mechanism: \"GRI-Mech 3.0\", \"Burke H2\" or \"Glarborg 2018\"." >&2; exit 1 ;;
esac
RUN="${K_RANGES_RUN:-physical_a4}"
TAG="${RUN#physical_}"
TEST_JOB="$PWD/minimal/jobs/shared_${TAG}_${KEY}_mpi.yaml"
WALK_JOB="$PWD/minimal/jobs/shared_${TAG}_${KEY}_walk_mpi.yaml"
RUN_FOLDER=results_${RUN}/minimal
SHARED_FOLDER=results_${RUN}/minimal_shared
for file in "$TEST_JOB" "$WALK_JOB" "$RUN_FOLDER/${STEM}_group.npz" "$RUN_FOLDER/${STEM}_verified_points.npz"; do
    if [[ ! -f "$file" ]]; then
        echo "$file does not exist: this job needs the job files and the results of the run $RUN." >&2
        exit 1
    fi
done
SAMPLES="${K_RANGES_SAMPLES:-64}"
BEST="${K_RANGES_BEST:-4}"
PYTHON="${PYTHON:-python}"
MPI_LAUNCH="${MPI_LAUNCH:-mpirun}"
echo "job ${SLURM_JOB_ID:-local} on ${SLURM_JOB_NODELIST:-$(hostname)}; MPI ranks: ${SLURM_NTASKS:-?}; mechanism: $MECHANISM; run: $RUN"

# The continuation job: submitted when Slurm sends USR1 near the time limit, and cancelled when the job ends before it.
RESUBMITS="${K_RANGES_RESUBMITS:-0}"
MOST_RESUBMITS="${K_RANGES_MOST_RESUBMITS:-5}"
NEXT_JOB=""
submit_continuation() {
    if (( RESUBMITS >= MOST_RESUBMITS )); then
        echo "near the time limit: $RESUBMITS continuation jobs were submitted already, thus no new job" >&2
        return
    fi
    local limit
    limit=$(squeue -h -j "$SLURM_JOB_ID" -o %l)
    if [[ -z "$limit" ]]; then
        echo "near the time limit: squeue does not give the time limit of job $SLURM_JOB_ID, thus no new job" >&2
        return
    fi
    # the continuation has the nodes, the ranks per node and the memory of this job (short allows 2 nodes, not 3)
    local layout=(--nodes="$SLURM_JOB_NUM_NODES")
    if [[ -n "${SLURM_NTASKS_PER_NODE:-}" ]]; then
        layout+=(--ntasks-per-node="$SLURM_NTASKS_PER_NODE")
    fi
    if [[ -n "${SLURM_MEM_PER_NODE:-}" ]]; then
        layout+=(--mem="${SLURM_MEM_PER_NODE}M")
    fi
    NEXT_JOB=$(sbatch --parsable --partition="$SLURM_JOB_PARTITION" --time="$limit" "${layout[@]}" \
        --job-name="$SLURM_JOB_NAME" --dependency=afterany:"$SLURM_JOB_ID" \
        --export=ALL,K_RANGES_RUN="$RUN",K_RANGES_RESUBMITS=$((RESUBMITS + 1)) \
        minimal/run_shared_a4_mpi.slurm "$MECHANISM")
    echo "near the time limit: job $NEXT_JOB continues on $SLURM_JOB_PARTITION (${layout[*]}), time limit $limit," \
         "after this job ends" >&2
}
trap submit_continuation USR1

# One stage over the MPI ranks. The stage goes in the background, because bash runs the trap only while it waits. The
# trap stops the wait (status above 128) but not the stage, thus the loop waits again while the stage is alive.
run_stage() {
    local job_file="$1"
    shift
    echo "=== $(date -u '+%Y-%m-%d %H:%M:%S') UTC: K_RANGES_JOB=$job_file python -m $*"
    # every rank reads the job when it imports the steps, thus the variable is set before the ranks start
    export K_RANGES_JOB="$job_file"
    $MPI_LAUNCH "$PYTHON" -m mpi4py.futures -m "$@" < /dev/null &
    local stage=$! status
    while :; do
        status=0
        wait "$stage" || status=$?
        if (( status > 128 )) && kill -0 "$stage" 2>/dev/null; then
            continue
        fi
        break
    done
    return $status
}

finish() {
    local status=$1
    if [[ -n "$NEXT_JOB" && $status -eq 0 ]]; then
        scancel "$NEXT_JOB"
        echo "the job ended before the time limit, thus job $NEXT_JOB is cancelled" >&2
    fi
    exit "$status"
}

status=0
if [[ ! -f "$RUN_FOLDER/${STEM}_multi_start_group.csv" ]]; then
    run_stage "$TEST_JOB" minimal.multi_start_group "$TEST_JOB" --samples "$SAMPLES" --best "$BEST" || status=$?
    (( status == 0 )) || finish $status
else
    echo "stage 1 is done: $RUN_FOLDER/${STEM}_multi_start_group.csv exists"
fi
if [[ ! -f "$RUN_FOLDER/${STEM}_shared_measurements.csv" ]]; then
    run_stage "$TEST_JOB" minimal.shared_measurements "$TEST_JOB" || status=$?
    (( status == 0 )) || finish $status
else
    echo "stage 2 is done: $RUN_FOLDER/${STEM}_shared_measurements.csv exists"
fi
if [[ ! -f "$SHARED_FOLDER/${STEM}_group.npz" ]]; then
    run_stage "$WALK_JOB" minimal.shared_group "$RUN_FOLDER" || status=$?
    (( status == 0 )) || finish $status
else
    echo "stage 3 is done: $SHARED_FOLDER/${STEM}_group.npz exists"
fi
run_stage "$WALK_JOB" minimal.run "$WALK_JOB" || status=$?
# The chain (K_RANGES_CHAIN=1, minimal/submit_all_a4_nguyen.sh): when the four stages end without an error, this job
# submits the job of the end holders of the same mechanism, with the job file minimal/jobs/end_holders_<tag>_mpi.yaml.
if [[ $status -eq 0 && "${K_RANGES_CHAIN:-0}" == 1 ]]; then
    END_JOB=$(sbatch --parsable --export=ALL,K_RANGES_RUN="$RUN" minimal/run_end_holders_mpi.slurm \
        "minimal/jobs/end_holders_${TAG}_mpi.yaml" "$MECHANISM") || status=$?
    echo "the chain: job ${END_JOB:-(not submitted)} finds the end holders of $MECHANISM" >&2
fi
finish $status
