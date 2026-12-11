#!/bin/bash
#SBATCH --job-name=k-ranges-gate-cut-boxes
#SBATCH --partition=west
#SBATCH --nodes=3
#SBATCH --ntasks-per-node=20
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=1-00:00:00
#SBATCH --output=gate-%x-%j.out
# Gate test 3 of the refine loop (checks/gate_cut_boxes.py, PLAN.md "Gate test 3"). The settings are those of
# minimal/run_minimal_mpi.slurm: one MPI rank on each core, rank 0 runs the test, and every other rank is a
# simulation process of the pool (mpi4py.futures.MPIPoolExecutor). --mem is for each node.
#
# The test reads these files of the folder results/minimal:
#   <stem>_group.npz and <stem>_region.npz, from the cluster run of steps 8 to 10 (stem: GRI-Mech_3.0);
#   gate_growing_box/samples.npz and gate_growing_box/fitting.npz, from gate test 2 on the laptop (GRI-Mech 3.0 only).
#   Copy them to the cluster before the job. Without them, the test starts from the samples of step 10, and it needs
#   faces_check.csv and <stem>_verified_points.npz for the known fitting points.
# The budget is 6 000 000 simulations: about 20 cuts or growths of 275 000 simulations each. At about 250
# simulations per second on 59 processes (the cluster run of steps 8 to 10), the budget takes about 7 hours.
# The script activates the environment. Go to the folder k_ranges, then:
#   sbatch checks/gate_cut_boxes_mpi.slurm                    GRI-Mech 3.0
#   sbatch checks/gate_cut_boxes_mpi.slurm "Burke H2"         another mechanism
# JOB_FILE sets the job file (default minimal/jobs/hydrogen_mpi.yaml; it must have run.executor: mpi).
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
if [[ ! -f checks/gate_cut_boxes.py || ! -f minimal/core.py ]]; then
    echo "Submit this script from the folder k_ranges (now: $PWD)." >&2
    exit 1
fi
MECHANISM="${1:-GRI-Mech 3.0}"
STEM="${MECHANISM// /_}"
for needed in "${STEM}_group.npz" "${STEM}_region.npz"; do
    if [[ ! -f "results/minimal/$needed" ]]; then
        echo "results/minimal/$needed is missing." >&2
        exit 1
    fi
done
for wanted in gate_growing_box/samples.npz gate_growing_box/fitting.npz; do
    if [[ ! -f "results/minimal/$wanted" ]]; then
        echo "Note: results/minimal/$wanted is missing; the test simulates more samples." >&2
    fi
done
JOB_FILE="${JOB_FILE:-minimal/jobs/hydrogen_mpi.yaml}"
MPI_LAUNCH="${MPI_LAUNCH:-mpirun}"
# Every rank reads the job when it imports the steps, thus every rank must have the same job file before it starts.
K_RANGES_JOB="$(cd "$(dirname "$JOB_FILE")" && pwd)/$(basename "$JOB_FILE")"
export K_RANGES_JOB
echo "job ${SLURM_JOB_ID:-local} on ${SLURM_JOB_NODELIST:-$(hostname)}; MPI ranks: ${SLURM_NTASKS:-?} (one runs the test)"
echo "python: $(command -v "$PYTHON"); job file: $K_RANGES_JOB; mechanism: $MECHANISM; launch: $MPI_LAUNCH"
$MPI_LAUNCH "$PYTHON" -m mpi4py.futures -m checks.gate_cut_boxes "$MECHANISM"
