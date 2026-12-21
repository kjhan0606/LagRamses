#!/bin/bash
#SBATCH --job-name=rar-phangs-rings
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/phangs_rings_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/phangs_rings_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
tables=provenance/results/phangs_v4_annuli
src=provenance/tools
out=/gpfs/kjhan/RAR_QUMOND/analysis/phangs_rings_${SLURM_JOB_ID:?}
rev=${1:?Supply exact revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$src/phangs_ring_screen.sbatch")
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" "$src"/{phangs_ring_screen,vla_angst_metadata}.py "$tables"/{sources,annuli}.csv \
  provenance/results/{rar_feature_sample_20261203/centres,lvhis_inputs/positions,halogas_1762090/screen,mhongoose_centres/geometry,vla_angst_metadata/screen}.csv | tar -xf -
sha256sum "$src"/*.py "$tables"/*.csv provenance/results/{rar_feature_sample_20261203/centres,lvhis_inputs/positions,halogas_1762090/screen,mhongoose_centres/geometry,vla_angst_metadata/screen}.csv > inputs.sha256
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun /home/kjhan/miniconda3/bin/python -EsB "$src"/phangs_ring_screen.py "$tables" .
sha256sum -c --status inputs.sha256
sha256sum counts.csv matches.csv revision.txt job.sbatch inputs.sha256 > artifacts.sha256
echo COMPLETE > COMPLETE
