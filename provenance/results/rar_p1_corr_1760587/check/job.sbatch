#!/bin/bash
#SBATCH --job-name=rar-p1-covcheck
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_covcheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_covcheck_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p1_covcheck.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 33554432
out=$base/analysis/rar_p1_covcheck_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" -- provenance/tools/rar_p1_covcheck.py \
  provenance/results/{ddo52_mass_audit_1759626/predictions.csv,rar_marginal_1759449/ddo52.csv,ddo52_hi_refit_1746289/products/comparison.csv} | tar xf -
src=$base/analysis/rar_p1_corr_1760587
(cd "$src";grep -Fxq VERIFIED COMPLETE;grep -Fxq 63339166bc3ecf03b1cbaf23da38fed52fade484 revision.txt;sha256sum -c --status artifacts.sha256 inputs.sha256)
cp "$src/bounds.csv" .
cmp "$src/bounds.csv" bounds.csv
cat > inputs.sha256 <<'SHA'
36027e534ae642f78a45ad18716ad11717f9c13646d5b21379eea13958e151c4  provenance/results/ddo52_mass_audit_1759626/predictions.csv
c1ca0c29a7e5b357c8da8018086b7ead6d599b56d136285758fe9eaa1cf3bce0  provenance/results/rar_marginal_1759449/ddo52.csv
39f2a2406fcebabed02ba3d37c11c059617446d882724e52fe05037c5aae8e74  provenance/results/ddo52_hi_refit_1746289/products/comparison.csv
SHA
sha256sum bounds.csv provenance/tools/*.py job.sbatch revision.txt >> inputs.sha256
sha256sum -c --status inputs.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -IB provenance/tools/rar_p1_covcheck.py
grep -Fxq PASS verification.txt
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 verification.txt > artifacts.sha256
echo VERIFIED > COMPLETE
