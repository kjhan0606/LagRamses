#!/bin/bash
#SBATCH --job-name=rar-g480-restrict
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_restrict_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_restrict_%j.err
set -Eeuo pipefail
umask 077
module purge
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
tools=provenance/tools/g480_restrict
cmp "$0" <(git -C "$repo" show "$rev:$tools.sbatch")
out=$base/analysis/g480_restrict_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ref=provenance/results
git -C "$repo" archive "$rev" "$tools.py" provenance/tools/lcdm_g434_trace_density.py "$ref"/{g480_mach_1763595/units.json,g480_reaudit_1762967/{inputs.sha256,artifacts.sha256},g480_fluid12_1763074/work/music.conf} | tar -xf -
ic=$base/initial_conditions/g480_reaudit_1762967
for f in artifacts.sha256 inputs.sha256;do cmp "$ic/$f" "$ref/g480_reaudit_1762967/$f"; done
(cd "$ic"; sha256sum -c --status inputs.sha256 artifacts.sha256)
roots=("$ic")
if [[ $2 == both ]]; then
    high=$base/initial_conditions/g480_fluid12_1763079
    grep -Fxq G480_FLUID_IC_AUDITED "$high/COMPLETE"
    cmp "$high/work/music.conf" "$ref/g480_fluid12_1763074/work/music.conf"
    (cd "$high"; sha256sum -c --status inputs.sha256 artifacts.sha256)
    roots+=("$high")
else
    test "$2" = low
fi
sha256sum "$ref/g480_mach_1763595/units.json" > parents.sha256
for path in "${roots[@]}"; do sha256sum "$path"/{inputs,artifacts}.sha256 >> parents.sha256; done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -Bs "$tools.py" "${roots[@]}"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 matched.csv > artifacts.sha256
echo "G480_RESTRICT_${2^^}" > COMPLETE
