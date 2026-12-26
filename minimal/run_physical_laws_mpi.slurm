#!/bin/bash
#SBATCH --job-name=k-ranges-laws
#SBATCH --partition=west
#SBATCH --nodes=3
#SBATCH --ntasks-per-node=20
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=3-00:00:00
#SBATCH --output=minimal-%x-%j.out
# Steps 6 to 9 of the physical run with the laws for one mechanism (minimal/jobs/physical_laws_<mechanism>_mpi.yaml):
# the fit test and the sensitivities at the base point, the group, the walks to the corners and the verified ranges.
# Step 4 (minimal/run_physical_laws_prepare.slurm) must be done first. The settings of the job are those of
# minimal/run_physical_mpi.slurm.
# If the job stops at the time limit, submit it again with the same mechanism and from_step 8.2 in its job file: the
# walk files that are complete in results_physical_laws/minimal/<mechanism>_walks/ are kept, and the other walks run
# again. The temperatures that the loop of the laws added (results_physical_laws/parameters/added_law_temperatures/)
# are kept too.
#
# Go to the folder k_ranges, then (or minimal/submit_physical_laws.sh for all three):
#   sbatch minimal/run_physical_laws_mpi.slurm "GRI-Mech 3.0"
#   sbatch minimal/run_physical_laws_mpi.slurm "Burke H2"
#   sbatch minimal/run_physical_laws_mpi.slurm "Glarborg 2018"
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
    "GRI-Mech 3.0")  JOB_FILE=minimal/jobs/physical_laws_gri_mpi.yaml ;;
    "Burke H2")      JOB_FILE=minimal/jobs/physical_laws_burke_mpi.yaml ;;
    "Glarborg 2018") JOB_FILE=minimal/jobs/physical_laws_glarborg_mpi.yaml ;;
    *) echo "Give one mechanism: \"GRI-Mech 3.0\", \"Burke H2\" or \"Glarborg 2018\"." >&2; exit 1 ;;
esac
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
$MPI_LAUNCH "$PYTHON" -m mpi4py.futures -m minimal.run "$K_RANGES_JOB"
