#!/bin/bash
#SBATCH --job-name=k-ranges-end-holders
#SBATCH --partition=short
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=30
#SBATCH --cpus-per-task=1
#SBATCH --mem=100G
#SBATCH --time=06:00:00
#SBATCH --output=minimal-%x-%j.out
# The constraints that hold each end of the verified ranges (minimal/end_holders.py) over several nodes: one MPI rank
# on each core; rank 0 runs end_holders.py, and every other rank is a simulation process of the pool
# (mpi4py.futures.MPIPoolExecutor). --mem is for each node. The job file must have run.executor: mpi. Each end needs
# 2n simulations of the group (n active parameters), about 1.45 million simulations for the three mechanisms of the
# run with law A4, thus about 10 minutes on 60 ranks. The partition short allows 2 nodes. An end whose file exists is not computed again, thus the same
# command continues a job that stopped.
# Go to the folder k_ranges, then:
#   sbatch minimal/run_end_holders_mpi.slurm minimal/jobs/end_holders_a4_mpi.yaml
# For one mechanism only, give it as the second argument:
#   sbatch minimal/run_end_holders_mpi.slurm minimal/jobs/end_holders_a4_nguyen_mpi.yaml "Burke H2"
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

if [[ $# -lt 1 || $# -gt 2 || ! -f "$1" ]]; then
    echo "Give one job file, relative to k_ranges, and at most one mechanism, for example: sbatch minimal/run_end_holders_mpi.slurm minimal/jobs/end_holders_a4_mpi.yaml" >&2
    exit 1
fi
# the second argument, when it is given, is the one mechanism of the job (end_holders.py --mechanism)
MECHANISM_OPTION=()
if [[ $# -eq 2 ]]; then
    MECHANISM_OPTION=(--mechanism "$2")
fi

PYTHON="${PYTHON:-python}"
MPI_LAUNCH="${MPI_LAUNCH:-mpirun}"
# Every rank reads the job when it imports the steps, thus every rank must have the same job file before it starts.
K_RANGES_JOB="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
export K_RANGES_JOB
echo "job ${SLURM_JOB_ID:-local} on ${SLURM_JOB_NODELIST:-$(hostname)}; MPI ranks: ${SLURM_NTASKS:-?} (one runs end_holders.py)"
echo "python: $(command -v "$PYTHON"); job file: $K_RANGES_JOB; launch: $MPI_LAUNCH"
$MPI_LAUNCH "$PYTHON" -m mpi4py.futures -m minimal.end_holders ${MECHANISM_OPTION[@]+"${MECHANISM_OPTION[@]}"}
