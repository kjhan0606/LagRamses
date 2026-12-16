#!/bin/bash
#SBATCH --job-name=rar-g480-mach
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_mach_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_mach_%j.err
set -Eeuo pipefail
umask 077
module purge
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
tools=provenance/tools/g480_mach
cmp "$0" <(git -C "$repo" show "$rev:$tools.sbatch")
out=$base/analysis/g480_mach_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ref=provenance/results
git -C "$repo" archive "$rev" "$tools.py" provenance/tools/lcdm_g434_trace_density.py "$ref"/{g480_pfix_run_1763411,g480_reaudit_1762967}/artifacts.sha256 | tar -xf -
ic=$base/initial_conditions/g480_reaudit_1762967
run=$base/runs/g480_pfix_run_1763411
cmp "$ic/artifacts.sha256" "$ref/g480_reaudit_1762967/artifacts.sha256"
cmp "$run/artifacts.sha256" "$ref/g480_pfix_run_1763411/artifacts.sha256"
(cd "$run"; sha256sum -c --status inputs.sha256 artifacts.sha256)
(cd "$ic"; sha256sum -c --status "$run/zoom/selected_inputs.sha256")
sha256sum "$run/artifacts.sha256" "$ic/artifacts.sha256" "$run/zoom/selected_inputs.sha256" > parents.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -Bs "$tools.py" "$ic" "$run/zoom"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 scales.csv units.json > artifacts.sha256
echo G480_MACH_COMPLETE > COMPLETE
