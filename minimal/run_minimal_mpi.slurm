#!/bin/bash
#SBATCH --job-name=k-ranges-minimal-mpi
#SBATCH --partition=west
#SBATCH --nodes=3
#SBATCH --ntasks-per-node=20
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=3-00:00:00
#SBATCH --output=minimal-%x-%j.out
# One MPI rank on each core: --nodes x --ntasks-per-node ranks. Rank 0 runs minimal/run.py, and every other rank is
# a simulation process of the pool (mpi4py.futures.MPIPoolExecutor). --mem is for each node.
# Add the partition of your cluster here, for example:  #SBATCH --partition=west
#
# Submits minimal/run.py with one job file over several nodes. The job file must have run.executor: mpi. The
# environment needs mpi4py, built with the MPI of the cluster, thus srun can start the ranks. For example:
#   module load openmpi        (the MPI module of the cluster)
#   pip install mpi4py         (in the Python environment, after the module is loaded)
# Activate the Python environment, go to the folder k_ranges, then for example:
#   sbatch minimal/run_minimal_mpi.slurm minimal/jobs/hydrogen_mpi.yaml
# PYTHON=/path/to/python sets the Python of the environment (default: python on the PATH).
# MPI_LAUNCH sets the command that starts the ranks (default: mpirun, using the Slurm allocation).
# Use MPI_LAUNCH="srun --mpi=pmix" only with a compatible Slurm/OpenMPI PMIx configuration.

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

if [[ $# -ne 1 || ! -f "$1" ]]; then
    echo "Give one job file, relative to k_ranges, for example: sbatch minimal/run_minimal_mpi.slurm minimal/jobs/hydrogen_mpi.yaml" >&2
    exit 1
fi

PYTHON="${PYTHON:-python}"
MPI_LAUNCH="${MPI_LAUNCH:-mpirun}"
# Every rank reads the job when it imports the steps, thus every rank must have the same job file before it starts.
K_RANGES_JOB="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
export K_RANGES_JOB
echo "job ${SLURM_JOB_ID:-local} on ${SLURM_JOB_NODELIST:-$(hostname)}; MPI ranks: ${SLURM_NTASKS:-?} (one runs run.py)"
echo "python: $(command -v "$PYTHON"); job file: $K_RANGES_JOB; launch: $MPI_LAUNCH"
$MPI_LAUNCH "$PYTHON" -m mpi4py.futures -m minimal.run "$K_RANGES_JOB"
