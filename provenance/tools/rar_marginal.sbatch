#!/bin/bash
#SBATCH --job-name=rar-marginal
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_marginal_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_marginal_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_marginal.sbatch")
out=$base/analysis/rar_marginal_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
echo 'Reanalysis of previously opened profiles. No simulations or snapshots. Budget 64 MiB.' > policy.txt
git -C "$repo" archive "$rev" -- provenance/tools/{rar_ring_projection,rar_marginal,test_rar_marginal}.py \
    provenance/results/rar_ring_projection_1759026/{artifacts.sha256,rings.json} \
    provenance/results/ddo52_fixed_field_1657967/{frozen_prediction.json,predicted_rings.csv,halo_sensitivity.csv,primary_azimuthal_sensitivity.csv,results.sha256} \
    provenance/results/ddo52_force_grid_1630196/{results.sha256,resolution_rings.csv} \
    provenance/results/ddo52_score_1662465/{results.sha256,score.json} \
    provenance/results/ddo52_hi_refit_1746289/{artifacts.sha256,products/comparison.csv} |tar xf -
find provenance -type f -print0 |sort -z|xargs -0 sha256sum > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
(cd provenance/tools; "$py" -Bs -m unittest -v test_rar_marginal) > tests.log 2>&1
"$py" -Bs provenance/tools/rar_marginal.py
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt policy.txt job.sbatch tests.log report.json pairs.csv ddo52.csv > artifacts.sha256
echo MARGINAL_TESTS_PASSED > COMPLETE
