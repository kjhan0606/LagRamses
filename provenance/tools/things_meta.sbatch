#!/bin/bash
#SBATCH --job-name=rar-things-meta
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/things_meta_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/things_meta_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 1073741824
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/things_meta.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/things_meta_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
p=provenance/results
git -C "$repo" archive "$rev" provenance/tools/{things_meta,vla_angst_metadata}.py "$p"/things_meta/{positions.tsv,irsa.csv} "$p"/{rar_feature_sample_20261203/centres,lvhis_inputs/positions,halogas_1762090/screen,mhongoose_centres/geometry,vla_angst_metadata/screen}.csv | tar -xf -
sha256sum "$p"/*/*.csv "$p"/things_meta/positions.tsv provenance/tools/*.py > parents.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/things_meta.py
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 screen.csv geometry.csv > artifacts.sha256
echo THINGS_META_COMPLETE > COMPLETE
