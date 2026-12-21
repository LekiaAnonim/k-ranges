#!/bin/bash
#SBATCH --job-name=k-ranges-widen
#SBATCH --partition=west
#SBATCH --nodes=3
#SBATCH --ntasks-per-node=20
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=3-00:00:00
#SBATCH --output=minimal-%x-%j.out
# Step 9.2 for one mechanism (minimal/jobs/widen_*_mpi.yaml): widen the allowed limits that hold an end of a verified
# range, continue the walks, write the verified ranges again, and repeat until the data define the ends or the limits
# reach their caps (minimal/widen_allowed.py). The settings of the job are those of minimal/run_continue_walk_mpi.slurm.
#
# Before the first run, this script copies the 100-round results of the mechanism from results/minimal_new_walk to
# results/minimal_widen (the group, the corners, the verified ranges and the walk folder). The run changes only the
# copy. It writes <stem>_allowed.csv (the limits now), <stem>_widenings.csv (one row for each limit that moved) and
# the verified ranges with the columns at_allowed_limit, low_limit_status and high_limit_status.
# If the job stops at the time limit, submit it again: it continues the walks that did not end, and it does not walk
# again where the limits did not move.
#
# Go to the folder k_ranges, then:
#   sbatch minimal/run_widen_mpi.slurm "GRI-Mech 3.0"
#   sbatch minimal/run_widen_mpi.slurm "Burke H2"
#   sbatch minimal/run_widen_mpi.slurm "Glarborg 2018"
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
    "GRI-Mech 3.0")  JOB_FILE=minimal/jobs/widen_gri_mpi.yaml ;;
    "Burke H2")      JOB_FILE=minimal/jobs/widen_burke_mpi.yaml ;;
    "Glarborg 2018") JOB_FILE=minimal/jobs/widen_glarborg_mpi.yaml ;;
    *) echo "Give one mechanism: \"GRI-Mech 3.0\", \"Burke H2\" or \"Glarborg 2018\"." >&2; exit 1 ;;
esac
STEM="${MECHANISM// /_}"
GROUP="results/minimal/${STEM}_group.npz"
FROM="results/minimal_new_walk"
TO="results/minimal_widen"
# the widening starts from the 100-round results, with the same group and start point
if [[ ! -f "$FROM/${STEM}_group.npz" || ! -f "$FROM/${STEM}_walks/start.npz" || ! -f "$FROM/${STEM}_verified.csv" ]]; then
    echo "the 100-round results of $MECHANISM are not complete in $FROM." >&2
    exit 1
fi
if ! cmp -s "$GROUP" "$FROM/${STEM}_group.npz"; then
    echo "$FROM/${STEM}_group.npz is not the same as $GROUP: the walk files belong to another group." >&2
    exit 1
fi
if [[ ! -d "$TO/${STEM}_walks" ]]; then
    mkdir -p "$TO"
    cp "$FROM/${STEM}_group.npz" "$FROM/${STEM}_corners.npz" "$FROM/${STEM}_verified.csv" \
       "$FROM/${STEM}_verified_points.npz" "$TO/"
    cp -R "$FROM/${STEM}_walks" "$TO/${STEM}_walks"
    echo "copied the 100-round results of $MECHANISM from $FROM to $TO"
fi

MPI_LAUNCH="${MPI_LAUNCH:-mpirun}"
# Every rank reads the job when it imports the steps, thus every rank must have the same job file before it starts.
K_RANGES_JOB="$(cd "$(dirname "$JOB_FILE")" && pwd)/$(basename "$JOB_FILE")"
export K_RANGES_JOB
echo "job ${SLURM_JOB_ID:-local} on ${SLURM_JOB_NODELIST:-$(hostname)}; MPI ranks: ${SLURM_NTASKS:-?} (one runs run.py)"
echo "python: $(command -v "$PYTHON"); job file: $K_RANGES_JOB; mechanism: $MECHANISM; launch: $MPI_LAUNCH"
$MPI_LAUNCH "$PYTHON" -m mpi4py.futures -m minimal.run "$K_RANGES_JOB"
