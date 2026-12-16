#!/bin/bash
#SBATCH --job-name=rar-g480_vratio
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_vratio_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_vratio_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_vratio.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/g480_vratio_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
src=/gpfs/kjhan/RAR_QUMOND/initial_conditions/lcdm_g480_fluid_1762772
grep -Fxq G480_FLUID_IC_AUDITED "$src/COMPLETE"
git -C "$repo" archive "$rev" provenance/tools/{g480_vratio,lcdm_g434_trace_density}.py | tar -xf -
(cd "$src"; sha256sum -c --status inputs.sha256 artifacts.sha256)
old=/gpfs/kjhan/RAR_QUMOND/initial_conditions/dmo_g480_l11_1758457
grep -Fxq G480_DMO_IC_VERIFIED "$old/COMPLETE"
(cd "$old"; sha256sum -c --status inputs.sha256 artifacts.sha256)
(cd "$src"; sha256sum -c --status parents.sha256 noise.sha256)
grep '  work/wnoise_' "$old/artifacts.sha256" | cmp - "$src/noise.sha256"
cmp "$old/points.txt" "$src/points.txt"
cmp "$old/provenance/results/lcdm_photometric_l12_inputs_1578517/200/transfer_z49.dat" "$src/transfer_z49.dat"
sha256sum "$src"/{inputs.sha256,artifacts.sha256,noise.sha256,transfer_z49.dat} "$old/artifacts.sha256" > parents.sha256
module purge
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/g480_vratio.py "$src" "$old"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 shells.csv > artifacts.sha256
echo G480_VRATIO > COMPLETE
