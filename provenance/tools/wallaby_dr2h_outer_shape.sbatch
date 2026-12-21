#!/bin/bash
#SBATCH --job-name=rar-dr2h-outer-shape
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dr2h_outer_shape_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dr2h_outer_shape_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/wallaby_dr2h_outer_shape.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/dr2h_outer_shape_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" archive "$rev" provenance/tools/{wallaby_dr2h_outer_shape,wallaby_dr2h_centre_force,ngc2403_radial_contrast,rar_paper2_wallaby_mock_velocity,rar_paper2_wallaby_nfw,rar_paper2_wallaby_force,rar_paper2_wallaby_hi_radial,rar_paper2_wallaby_optical_geometry,rar_paper2_wallaby_sps,ngc2403_fr02_periodic_boxes}.py \
 provenance/results/{dr2h_centre_force_1804743,dr2h_centre_force_1804753,dr2h_centre_1804734/annuli.csv,rar_p2_dr2h_select_1773332/candidates.csv,rar_p2_dr2h_groups_1773311/associations.csv,rar_p2_dr2h_predict_1773349/{hmf.csv,artifacts.sha256},rar_p2_dr2h_profiles_1773173/geometry_fits.csv,rar_p2_dr2h_optical_1769304/merged_manifest.csv,rar_p2_dr2h_chancount_1773200/manifest.csv} | tar xf -
parent=rar_p2_dr2h_predict_1773349
live=/gpfs/kjhan/RAR_QUMOND/analysis/$parent
cmp "provenance/results/$parent/artifacts.sha256" "$live/artifacts.sha256"
(cd "$live"; grep -Fxq DR2H_PREDICTIONS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
ln -s "$live/draws.npz" "provenance/results/$parent/draws.npz"
for id in 1804743 1804753; do
 (cd "provenance/results/dr2h_centre_force_$id"; grep -Fxq DR2H_CENTRE_FORCES_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
done
sha256sum provenance/results/*/*.csv provenance/results/*/*.npz provenance/results/dr2h_centre_force_*/artifacts.sha256 provenance/tools/*.py >inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/wallaby_dr2h_outer_shape.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 shape.csv mixing.csv >artifacts.sha256
echo DR2H_OUTER_SHAPE_VERIFIED >COMPLETE
