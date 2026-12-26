#!/bin/bash
#SBATCH --job-name=k-ranges-laws
#SBATCH --partition=west
#SBATCH --nodes=3
#SBATCH --ntasks-per-node=20
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=3-00:00:00
#SBATCH --output=minimal-%x-%j.out
#SBATCH --signal=B:USR1@900
# Steps 6 to 9 of the physical run with the laws for one mechanism (minimal/jobs/physical_laws_<mechanism>_mpi.yaml):
# the fit test and the sensitivities at the base point, the group, the walks to the corners and the verified ranges.
# Step 4 (minimal/run_physical_laws_prepare.slurm) must be done first. The settings of the job are those of
# minimal/run_physical_mpi.slurm.
# Slurm sends the signal USR1 to this script 15 minutes before the time limit (--signal). The script then submits a
# job that continues the run on the same partition with the same time limit. That job starts when this job ends
# (--dependency=afterany). It runs the job file physical_laws_<mechanism>_resume_mpi.yaml (from_step 8.2) when the group
# of step 8.1 exists, and the first job file again when it does not. The walk files that are complete in
# results_physical_laws/minimal/<mechanism>_walks/ are kept, and the walk that was in progress runs again from its start.
# The temperatures that the loop of the laws added (results_physical_laws/parameters/added_law_temperatures/) are kept
# too. When the run ends before the time limit, the script cancels the continuation job. K_RANGES_MOST_RESUBMITS (default
# 5) limits the number of continuation jobs in a chain.
#
# Go to the folder k_ranges, then (or minimal/submit_physical_laws.sh for all three):
#   sbatch minimal/run_physical_laws_mpi.slurm "GRI-Mech 3.0"
#   sbatch minimal/run_physical_laws_mpi.slurm "Burke H2"
#   sbatch minimal/run_physical_laws_mpi.slurm "Glarborg 2018"
# To continue a run by hand from step 8.2, add resume:  sbatch minimal/run_physical_laws_mpi.slurm "Burke H2" resume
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
MODE="${2:-}"
case "$MECHANISM" in
    "GRI-Mech 3.0")  KEY=gri;      STEM=GRI-Mech_3.0 ;;
    "Burke H2")      KEY=burke;    STEM=Burke_H2 ;;
    "Glarborg 2018") KEY=glarborg; STEM=Glarborg_2018 ;;
    *) echo "Give one mechanism: \"GRI-Mech 3.0\", \"Burke H2\" or \"Glarborg 2018\"." >&2; exit 1 ;;
esac
case "$MODE" in
    "")     JOB_FILE=minimal/jobs/physical_laws_${KEY}_mpi.yaml ;;
    resume) JOB_FILE=minimal/jobs/physical_laws_${KEY}_resume_mpi.yaml ;;
    *) echo "The second argument can only be resume (now: $MODE)." >&2; exit 1 ;;
esac
GROUP_FILE="results_physical_laws/minimal/${STEM}_group.npz"
if [[ "$MODE" == resume && ! -f "$GROUP_FILE" ]]; then
    echo "$GROUP_FILE does not exist, thus the run cannot continue from step 8.2: submit without resume." >&2
    exit 1
fi
if [[ ! -f results_physical_laws/parameters/parameters.csv || ! -f results_physical_laws/parameters/base_points.csv ]]; then
    echo "step 4 of the physical run with the laws is not done: submit minimal/run_physical_laws_prepare.slurm first." >&2
    exit 1
fi

MPI_LAUNCH="${MPI_LAUNCH:-mpirun}"
# Every rank reads the job when it imports the steps, thus every rank must have the same job file before it starts.
K_RANGES_JOB="$(cd "$(dirname "$JOB_FILE")" && pwd)/$(basename "$JOB_FILE")"
export K_RANGES_JOB
echo "job ${SLURM_JOB_ID:-local} on ${SLURM_JOB_NODELIST:-$(hostname)}; MPI ranks: ${SLURM_NTASKS:-?} (one runs run.py)"
echo "python: $(command -v "$PYTHON"); job file: $K_RANGES_JOB; launch: $MPI_LAUNCH"

# The continuation job: submitted when Slurm sends USR1 near the time limit, and cancelled when the run ends before it.
RESUBMITS="${K_RANGES_RESUBMITS:-0}"
MOST_RESUBMITS="${K_RANGES_MOST_RESUBMITS:-5}"
NEXT_JOB=""
STARTED=$(mktemp)    # its time of change is the start of this job
submit_continuation() {
    if (( RESUBMITS >= MOST_RESUBMITS )); then
        echo "near the time limit: $RESUBMITS continuation jobs were submitted already, thus no new job" >&2
        return
    fi
    local limit next_mode=""
    limit=$(squeue -h -j "$SLURM_JOB_ID" -o %l)
    if [[ -z "$limit" ]]; then
        echo "near the time limit: squeue does not give the time limit of job $SLURM_JOB_ID, thus no new job" >&2
        return
    fi
    # the group file counts only when this job continued from it or wrote it (a file of an earlier attempt does not)
    if [[ "$MODE" == resume || "$GROUP_FILE" -nt "$STARTED" ]]; then
        next_mode=resume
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
        --dependency=afterany:"$SLURM_JOB_ID" --export=ALL,K_RANGES_RESUBMITS=$((RESUBMITS + 1)) \
        minimal/run_physical_laws_mpi.slurm "$MECHANISM" $next_mode)
    echo "near the time limit: job $NEXT_JOB continues the run (${next_mode:-from the first step}) on" \
         "$SLURM_JOB_PARTITION (${layout[*]}), time limit $limit, after this job ends" >&2
}
trap submit_continuation USR1

# The run goes in the background, because bash runs the trap only while it waits. The trap stops the wait (status
# above 128) but not the run, thus the loop waits again while the run is alive. The wait that ends with the run gives
# its exit status.
$MPI_LAUNCH "$PYTHON" -m mpi4py.futures -m minimal.run "$K_RANGES_JOB" < /dev/null &
RUN=$!
while :; do
    status=0
    wait "$RUN" || status=$?
    if (( status > 128 )) && kill -0 "$RUN" 2>/dev/null; then
        continue
    fi
    break
done
if [[ -n "$NEXT_JOB" && $status -eq 0 ]]; then
    scancel "$NEXT_JOB"
    echo "the run ended before the time limit, thus job $NEXT_JOB is cancelled" >&2
fi
rm -f "$STARTED"
exit $status
