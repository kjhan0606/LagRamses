#!/bin/bash
#SBATCH --job-name=rar-g480_traceband
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_traceband_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_traceband_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_traceband.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/g480_traceband_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
ref=provenance/results/g480_symbol_1763009
git -C "$repo" archive "$rev" provenance/tools/{g480_traceband,g480_bandrms,lcdm_g434_trace_density}.py "$ref" | tar -xf -
(cd "$ref"; sha256sum -c --status artifacts.sha256)
old=/gpfs/kjhan/RAR_QUMOND/initial_conditions/dmo_g480_l11_1758457
grep -Fxq G480_DMO_IC_VERIFIED "$old/COMPLETE"
(cd "$old"; sha256sum -c --status inputs.sha256 artifacts.sha256)
grep -F "  $old/artifacts.sha256" "$ref/parents.sha256" > parents.sha256
sha256sum -c --status parents.sha256
module purge
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/g480_traceband.py "$old"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 octets.csv zones.csv > artifacts.sha256
echo G480_TRACEBAND > COMPLETE
