#!/bin/bash
#SBATCH --job-name=rar-dr2h-centre
#SBATCH --ntasks=1
#SBATCH --partition=normal
#SBATCH --mem=2G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dr2h_centre_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dr2h_centre_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/wallaby_dr2h_central_hi.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/dr2h_centre_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" archive "$rev" provenance/tools/{wallaby_dr2h_central_hi,rar_paper2_wallaby_hi_radial,rar_paper2_wallaby_optical_geometry}.py \
 provenance/results/{wallaby_dr2h_aliases/aliases.csv,rar_p2_dr2h_select_1773332/candidates.csv,rar_p2_dr2h_groups_1773311/{associations,geometry_summary}.csv,rar_p2_dr2h_optical_1769304/merged_manifest.csv,rar_p2_dr2h_chancount_1773200/manifest.csv} | tar xf -
sha256sum provenance/results/*/* provenance/tools/*.py >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/wallaby_dr2h_central_hi.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 annuli.csv contrasts.csv >artifacts.sha256
echo DR2H_CENTRAL_PHOTOMETRY_VERIFIED >COMPLETE
