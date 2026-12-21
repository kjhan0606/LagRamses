#!/bin/bash
#SBATCH --job-name=rar-dr1-beam-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dr1_beam_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dr1_beam_pair_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?source revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/wallaby_dr1_beam_overlap.sbatch)
out=$base/dr1_beam_pair_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in wallaby_dr1_paper2_identity/crossmatch.csv rar_p2_wallaby_optgeom_1769032/geometry_fits.csv rar_p2_wallaby_audit_1768732/map_audit.csv; do
    show "results/$f" >"${f##*/}"
done
show results/rar_p2_wallaby_hi_radial_1769068/inputs.sha256 | awk '$2 ~ /manifest.csv$/ {print}' >manifests.sha256
test "$(wc -l <manifests.sha256)" -eq 2
sha256sum --strict --status -c manifests.sha256
cp "$base/rar_p2_wallaby_maps_1768714/manifest.csv" moment.csv
cp "$base/rar_p2_wallaby_chancount_1768961/manifest.csv" counts.csv
for tool in wallaby_dr1_beam_overlap rar_paper2_wallaby_{optical_geometry,hi_radial}; do show "tools/$tool.py" >"$tool.py"; done
sha256sum *py *csv manifests.sha256 >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB wallaby_dr1_beam_overlap.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt inputs.sha256 job.sbatch overlap.csv >artifacts.sha256
echo DR1_BEAM_PAIR_VERIFIED >COMPLETE
