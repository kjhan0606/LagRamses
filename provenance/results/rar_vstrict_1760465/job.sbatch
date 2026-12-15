#!/bin/bash
#SBATCH --job-name=rar-vstrict
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_vstrict_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_vstrict_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_vstrict.sbatch")
out=$base/analysis/rar_vstrict_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" -- provenance/tools/rar_{vstrict,vpower,convex,convex_pair}.py \
    provenance/results/rar_convex_pair_1760388/bounds.json \
    provenance/results/ddo47_outer_1756508/{0..5}/{products/rings.csv,artifacts.sha256} \
    provenance/results/ddo133_field_1753130/{0..3}/{products/curves.csv,artifacts.sha256} |tar xf -
src=$base/analysis/rar_vpower_1760448
(cd "$src"; grep -Fxq 263f2d3b8f7a23c1d037bd3b2285261e15979732 revision.txt;grep -Fxq RAR_SPEED_POWER_CHECKED COMPLETE
 sha256sum --status -c inputs.sha256 artifacts.sha256)
cp "$src"/{fits.json,precision.csv} .
echo '2a6b4318b37c48d1bde50eebd832159b7586dc75f82e4dc98033850806470149  fits.json' | sha256sum --status -c
find provenance fits.json precision.csv -type f -print0|sort -z|xargs -0 sha256sum > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -Bs provenance/tools/rar_vstrict.py | tee summary.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.txt strict.csv smooth.json > artifacts.sha256
echo RAR_STRICT_CHECKED > COMPLETE
