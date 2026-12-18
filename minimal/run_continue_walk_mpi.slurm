#!/bin/bash
#SBATCH --job-name=k-ranges-continue-walk
#SBATCH --partition=west
#SBATCH --nodes=3
#SBATCH --ntasks-per-node=20
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=3-00:00:00
#SBATCH --output=minimal-%x-%j.out
# Steps 8.2 (the walk to the corners) and 9 (the verified range) again for one mechanism, with continue_walks: true and
# most_rounds: 100 (minimal/jobs/continue_walk_*_mpi.yaml). The settings of the job are those of
# minimal/run_new_walk_mpi.slurm: one MPI rank on each core, rank 0 runs minimal/run.py, and every other rank is a
# simulation process of the pool. --mem is for each node.
#
# The run reads the walk files of the 40-round run in results/minimal_new_walk/<stem>_walks/. A walk continues when it
# stopped at 40 rounds, or when its corner is short of a point that another walk found (walk_to_corners.continuation).
# It begins at the farthest known point on its side, and it can do 100 rounds in all. The other walks are read from
# their files. The walks that continue (from a dry selection on 2026-12-18):
#   GRI-Mech 3.0    4 walks:  rows 6 low, 12 low, 38 high (40 rounds); row 36 high (short of point 29)
#   Burke H2       11 walks:  rows 12 high, 13 low, 22 high, 23 low, 41 low, 80 high, 83 low (40 rounds);
#                             rows 1 low, 31 high, 36 high, 37 high (short of another point)
#   Glarborg 2018   6 walks:  rows 12 high, 22 high, 23 low, 26 high, 80 low (40 rounds); row 25 low (short of point 10)
# A continued walk writes its file again, with the simulations of both walks and the earlier corner. Before the first
# run, this script copies the walk folder to <stem>_walks_40_rounds, thus the 40-round files stay as they are. The
# run then writes <stem>_corners.npz, <stem>_verified.csv and <stem>_verified_points.npz again.
# If the job stops at the time limit, submit it again: a walk that has continued does not continue a second time.
#
# Cost: a round needs about 2 x (active parameters) x (group size) simulations for the slopes: 14 586 for GRI-Mech 3.0,
# 18 228 for Burke H2 and 16 378 for Glarborg 2018. If each walk does all its rounds, the run needs at most 4.2, 15.1 and
# 6.8 million simulations. The 40-round jobs did 340 (GRI-Mech 3.0), 206 (Burke H2) and 208 (Glarborg 2018) simulations
# per second, thus at most about 4, 20 and 9 hours. Walks that stop earlier make the job shorter.
#
# Go to the folder k_ranges, then:
#   sbatch minimal/run_continue_walk_mpi.slurm "GRI-Mech 3.0"
#   sbatch minimal/run_continue_walk_mpi.slurm "Burke H2"
#   sbatch minimal/run_continue_walk_mpi.slurm "Glarborg 2018"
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
    "GRI-Mech 3.0")  JOB_FILE=minimal/jobs/continue_walk_gri_mpi.yaml ;;
    "Burke H2")      JOB_FILE=minimal/jobs/continue_walk_burke_mpi.yaml ;;
    "Glarborg 2018") JOB_FILE=minimal/jobs/continue_walk_glarborg_mpi.yaml ;;
    *) echo "Give one mechanism: \"GRI-Mech 3.0\", \"Burke H2\" or \"Glarborg 2018\"." >&2; exit 1 ;;
esac
STEM="${MECHANISM// /_}"
GROUP="results/minimal/${STEM}_group.npz"
COPY="results/minimal_new_walk/${STEM}_group.npz"
WALKS="results/minimal_new_walk/${STEM}_walks"
KEPT="results/minimal_new_walk/${STEM}_walks_40_rounds"
# the walks continue from the files of the 40-round run, with the same group and start point
if [[ ! -f "$COPY" || ! -f "$WALKS/start.npz" ]]; then
    echo "$COPY or $WALKS/start.npz is missing: run minimal/run_new_walk_mpi.slurm first." >&2
    exit 1
fi
if ! cmp -s "$GROUP" "$COPY"; then
    echo "$COPY is not the same as $GROUP: the walk files belong to another group." >&2
    exit 1
fi
if [[ ! -d "$KEPT" ]]; then
    cp -R "$WALKS" "$KEPT"
    echo "copied $WALKS to $KEPT"
fi

MPI_LAUNCH="${MPI_LAUNCH:-mpirun}"
# Every rank reads the job when it imports the steps, thus every rank must have the same job file before it starts.
K_RANGES_JOB="$(cd "$(dirname "$JOB_FILE")" && pwd)/$(basename "$JOB_FILE")"
export K_RANGES_JOB
echo "job ${SLURM_JOB_ID:-local} on ${SLURM_JOB_NODELIST:-$(hostname)}; MPI ranks: ${SLURM_NTASKS:-?} (one runs run.py)"
echo "python: $(command -v "$PYTHON"); job file: $K_RANGES_JOB; mechanism: $MECHANISM; launch: $MPI_LAUNCH"
$MPI_LAUNCH "$PYTHON" -m mpi4py.futures -m minimal.run "$K_RANGES_JOB"
