#!/bin/bash
#SBATCH --job-name=rar-p2-dr2h-power
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_power_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_dr2h_power_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_dr2h_power.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_power_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
base=/gpfs/kjhan/RAR_QUMOND/analysis
parent=$base/rar_p2_dr2h_predict_1773349
chan=$base/rar_p2_dr2h_chancount_1773200
(cd "$parent"; grep -Fxq DR2H_PREDICTIONS_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
git -C "$repo" archive "$rev" provenance/tools/rar_paper2_{dr2h_power,dr2h_shape,dr2h_spectral,dr2h_mock,wallaby_mock_velocity,wallaby_hi_radial,wallaby_optical_geometry}.py provenance/results/{rar_p2_dr2h_select_1773332/candidates.csv,rar_p2_dr2h_profiles_1773173/geometry_fits.csv,rar_p2_dr2h_hi_1773203/hi_profiles.csv,rar_p2_dr2h_optical_1769304/merged_manifest.csv,rar_p2_dr2h_chancount_1773200/manifest.csv,wallaby_dr2h_paper2_frame/source_metadata.csv} | tar xf -
previous=$base/rar_p2_dr2h_mock_1773397
(cd "$previous"; grep -Fxq DR2H_MOCK_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
spectral=$base/rar_p2_dr2h_spectral_1773413
efe=$base/rar_p2_dr2h_efe_1773394
for folder in "$spectral" "$efe"; do (cd "$folder"; test -f COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256); done
stress=$base/rar_p2_dr2h_stress_1773437
(cd "$stress"; grep -Fxq DR2H_STRESS_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$efe/efe_rings.csv" .
sha256sum "$stress/stress.csv" efe_rings.csv "$spectral/scores.csv" "$previous/mocks.npz" provenance/tools/*.py provenance/results/*/*.csv "$parent"/{contract.json,draws.npz} job.sbatch revision.txt > inputs.sha256
export DR2H_POWER=1 DR2H_QUADRATIC=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=2
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/rar_paper2_dr2h_shape.py "$parent" "$chan/channel_count" "$previous/mocks.npz" "$spectral/scores.csv" "$stress/stress.csv" > summary.txt
sha256sum --strict --status -c inputs.sha256
git -C "$repo" show "$rev:provenance/results/rar_p2_dr2h_shape_1773557/shape.csv" | cmp - shape.csv
for f in quadratic.csv precision.csv;do git -C "$repo" show "$rev:provenance/results/rar_p2_dr2h_quadratic_1778380/$f" | cmp - "$f";done
sha256sum inputs.sha256 scores.csv stress.csv shape.csv quadratic.csv precision.csv power.csv job.sbatch revision.txt summary.txt > artifacts.sha256
echo DR2H_POWER_VERIFIED > COMPLETE
