#!/bin/bash
#SBATCH --job-name=rar-g480-disp
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_displaced_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_displaced_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_displaced.sbatch")
job=${2:?IC job}
case "$job" in
  1758457) level=11 ;;
  1758504) level=12 ;;
  *) exit 2 ;;
esac
ic=$base/initial_conditions/dmo_g480_l${level}_$job
grep -Fxq G480_DMO_IC_VERIFIED "$ic/COMPLETE"
root=$base/analysis/g480_displaced_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
echo "$rev" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
map=$base/analysis/dmo_lagrangian_id_1269366/cell_xyz_by_id.npy
echo "c0de6ba260c2d693eaa60d765d6a285a8db9883669ac41afe8287c386ab77ae4  $map" > parents.sha256
awk -v root="$ic/" '$2 ~ /^(audit.json|points.txt|ics\/level_008\/ic_deltab|ics\/level_01[12]\/ic_(refmap|posc[xyz]))$/ {print $1"  "root $2}' "$ic/inputs.sha256" "$ic/artifacts.sha256" >> parents.sha256
sha256sum -c --status parents.sha256
git -C "$repo" archive "$rev" provenance/tools provenance/results/ngc1744_regions_1758353 | tar -xf -
(cd provenance/results/ngc1744_regions_1758353; sha256sum -c --status artifacts.sha256)
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/g480_displaced.py "$ic" "$map"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 by_parent.csv displaced.json > artifacts.sha256
echo G480_DISPLACED_ONLY > COMPLETE
