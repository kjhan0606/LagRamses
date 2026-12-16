#!/bin/bash
#SBATCH --job-name=rar-things-grav
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/things_grav_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/things_grav_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 1073741824
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/things_grav.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/things_grav_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
p=provenance/results
target=$p/things_meta_1764128
git -C "$repo" archive "$rev" provenance/tools/{things_grav,vla_angst_light,vla_angst_metadata}.py "$target"/{screen.csv,geometry.csv,artifacts.sha256} "$p"/things_hi_1764139/{summary.csv,pairs.csv,maps.csv,artifacts.sha256} "$p"/things_sky/sky.csv | tar -xf -
(cd "$target"; sha256sum -c --ignore-missing artifacts.sha256)
(cd "$p"/things_hi_1764139; sha256sum -c --ignore-missing artifacts.sha256)
[[ $2 =~ ^[0-9]+$ ]]
light=/gpfs/kjhan/RAR_QUMOND/analysis/things_light_$2
grep -Fxq THINGS_LIGHT_COMPLETE "$light/COMPLETE"
grep -Fxq 55896e8b297b759811f7ae14f53b4085b6b26640 "$light/revision.txt"
(cd "$light"; sha256sum -c --status artifacts.sha256)
case "$3" in 2|4) ;; *) exit 2 ;; esac
echo "$3" > dx.txt
sha256sum "$light"/{manifest,pairs,summary}.csv "$p"/*/*.csv provenance/tools/*.py > parents.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/things_grav.py /home/kjhan/BackUP/rar/data/things/s4g_20261216 /home/kjhan/BackUP/rar/data/things/independent_mom0_20261216 "$light" "$3"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 dx.txt sources.csv details.csv summary.csv > artifacts.sha256
echo THINGS_GRAV_COMPLETE > COMPLETE
