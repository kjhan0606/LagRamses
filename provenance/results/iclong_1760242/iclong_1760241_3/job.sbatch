#!/bin/bash
#SBATCH --job-name=rar-iclong
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iclong_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iclong_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/iclong.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/iclong_${SLURM_ARRAY_JOB_ID:?}_${SLURM_ARRAY_TASK_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/{lvhis_1759922/screen.csv,lvhis_na_1759984/screen.csv,ic5152_inputs} | tar -xf -
input=/home/kjhan/BackUP/rar/data/mhongoose/w1_screen/s4g.csv
echo "335fcd9da6ff23c96b9671554bd98edbe8a719f9ffbde1a19acec81bf4da9357  $input" > parents.sha256
maps=/home/kjhan/BackUP/rar/data/lvhis_na
sed "s|  |  $maps/|" provenance/results/ic5152_inputs/maps.sha256 >> parents.sha256
sha256sum -c --status parents.sha256
parent=$base/ic5152_1760075
grep -Fxq IC5152_COMPLETE "$parent/COMPLETE"
(cd "$parent"; sha256sum -c --status artifacts.sha256)
sha256sum "$parent/artifacts.sha256" >> parents.sha256
id=$((1760140+${SLURM_ARRAY_TASK_ID:?}))
test "$id" -ge 1760140 && test "$id" -le 1760151
ref=$base/icshape_1760188_${SLURM_ARRAY_TASK_ID}
grep -Fxq ICSHAPE_COMPLETE "$ref/COMPLETE"
(cd "$ref"; sha256sum -c --status artifacts.sha256 parents.sha256)
sha256sum "$ref/artifacts.sha256" >> parents.sha256
echo "$id" > case.txt
if type module >/dev/null 2>&1; then module purge; fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/icshape.py "$maps" "$parent" "$ref" 12 > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.txt response.csv checks.csv case.txt harmonics.csv metrics.csv > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo ICLONG_COMPLETE > COMPLETE
