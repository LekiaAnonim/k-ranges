#!/bin/bash
#SBATCH --job-name=k-ranges-new-walk
#SBATCH --partition=west
#SBATCH --nodes=3
#SBATCH --ntasks-per-node=20
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=3-00:00:00
#SBATCH --output=minimal-%x-%j.out
# Steps 8.2 (the walk to the corners) and 9 (the verified range) again, with the new walk of 2026-12-13, for one
# mechanism. The settings are those of minimal/run_minimal_mpi.slurm: one MPI rank on each core, rank 0 runs
# minimal/run.py, and every other rank is a simulation process of the pool. --mem is for each node.
#
# The walk starts at the start point of step 8.1 of the cluster run of 2026-12-10. This script copies
# results/minimal/<stem>_group.npz to results/minimal_new_walk/ before the run, thus the old results stay as they are.
# The run writes into results/minimal_new_walk/:
#   <stem>_walks/          every direct simulation of the walk: start.npz, and one file for each walk
#   <stem>_corners.npz     the corners (step 8.2)
#   <stem>_verified.csv    the verified range, and <stem>_verified_points.npz (step 9)
# Each walk file is written when its walk ends. If the job stops at the time limit, submit it again: the walk reads the
# files that exist and continues with the next walk.
#
# Cost: a round of a walk needs about 2 x (active parameters) x (group size) simulations for the slopes, for example
# about 15 000 for GRI-Mech 3.0. A walk has at most 40 rounds. At about 200 simulations per second on 59 processes, a
# mechanism can need 1 to 3 days. The three mechanisms can run at the same time as three jobs.
#
# Go to the folder k_ranges, then:
#   sbatch minimal/run_new_walk_mpi.slurm "GRI-Mech 3.0"
#   sbatch minimal/run_new_walk_mpi.slurm "Burke H2"
#   sbatch minimal/run_new_walk_mpi.slurm "Glarborg 2018"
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
    "GRI-Mech 3.0")  JOB_FILE=minimal/jobs/new_walk_gri_mpi.yaml ;;
    "Burke H2")      JOB_FILE=minimal/jobs/new_walk_burke_mpi.yaml ;;
    "Glarborg 2018") JOB_FILE=minimal/jobs/new_walk_glarborg_mpi.yaml ;;
    *) echo "Give one mechanism: \"GRI-Mech 3.0\", \"Burke H2\" or \"Glarborg 2018\"." >&2; exit 1 ;;
esac
STEM="${MECHANISM// /_}"
GROUP="results/minimal/${STEM}_group.npz"
COPY="results/minimal_new_walk/${STEM}_group.npz"
if [[ ! -f "$GROUP" ]]; then
    echo "$GROUP is missing: the walk needs the group and the start point of step 8.1." >&2
    exit 1
fi
mkdir -p results/minimal_new_walk
if [[ -f "$COPY" ]]; then
    if ! cmp -s "$GROUP" "$COPY"; then
        echo "$COPY is not the same as $GROUP. Remove results/minimal_new_walk/${STEM}_* to start again." >&2
        exit 1
    fi
else
    cp "$GROUP" "$COPY"
fi

MPI_LAUNCH="${MPI_LAUNCH:-mpirun}"
# Every rank reads the job when it imports the steps, thus every rank must have the same job file before it starts.
K_RANGES_JOB="$(cd "$(dirname "$JOB_FILE")" && pwd)/$(basename "$JOB_FILE")"
export K_RANGES_JOB
echo "job ${SLURM_JOB_ID:-local} on ${SLURM_JOB_NODELIST:-$(hostname)}; MPI ranks: ${SLURM_NTASKS:-?} (one runs run.py)"
echo "python: $(command -v "$PYTHON"); job file: $K_RANGES_JOB; mechanism: $MECHANISM; launch: $MPI_LAUNCH"
$MPI_LAUNCH "$PYTHON" -m mpi4py.futures -m minimal.run "$K_RANGES_JOB"
