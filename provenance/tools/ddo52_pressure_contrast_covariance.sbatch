#!/bin/bash
#SBATCH --job-name=rar-ddo52-pressure-cov
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_pressure_contrast_covariance_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_pressure_contrast_covariance_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass committed revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_pressure_contrast_covariance.sbatch")
out=$base/analysis/ddo52_pressure_contrast_covariance_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
for f in ddo52_pressure_contrast_covariance.py ddo52_ring_covariance.py; do git -C "$repo" show "$rev:provenance/tools/$f" > "$f"; done
git -C "$repo" show "$rev:provenance/results/ddo52_natural_score_1765015/manifest.json" > manifest.json
git -C "$repo" show "$rev:provenance/results/ddo52_natural_score_1765015/plan.json" > plan.json
printf '%s  %s\n' 1d04952db21a376fa3ada2d636cf2f2314160b381397203129f23c89723903a6 manifest.json 7eaa14e3991794f01679c3b634c653378674a5947a06f7593780d24e950840a9 plan.json | sha256sum --strict --status -c
printf '%s\n' 'Read existing scored synthetic recovery JSONs only. No observed velocities, new cubes, snapshots or backups.' > output_policy.txt
sha256sum job.sbatch revision.txt *.py manifest.json plan.json output_policy.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB ddo52_pressure_contrast_covariance.py manifest.json plan.json > covariance.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 covariance.json > artifacts.sha256
printf '%s\n' DDO52_PRESSURE_CONTRAST_COVARIANCE_RECORDED > COMPLETE
