#!/bin/bash
# Submit the physical run: step 4 once (minimal/run_physical_prepare.slurm), then steps 7 to 9 for each mechanism
# (minimal/run_physical_mpi.slurm). The jobs of the mechanisms start only when step 4 and its check end without an
# error (--dependency=afterok).
# Go to the folder k_ranges, then:  bash minimal/submit_physical.sh
set -euo pipefail
cd "$(dirname "$0")/.."
prepare=$(sbatch --parsable minimal/run_physical_prepare.slurm)
echo "step 4: job $prepare"
for mechanism in "GRI-Mech 3.0" "Burke H2" "Glarborg 2018"; do
    job=$(sbatch --parsable --dependency=afterok:"$prepare" minimal/run_physical_mpi.slurm "$mechanism")
    echo "$mechanism: job $job (starts after job $prepare)"
done
