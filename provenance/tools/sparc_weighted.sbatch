#!/bin/bash
#SBATCH --job-name=rar-sparc-weighted
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/sparc_weighted_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/sparc_weighted_%j.err
set -euo pipefail
umask 077
module purge
repo=$PWD
base=/gpfs/kjhan/RAR_QUMOND
target=$base/analysis/sparc_weighted_$SLURM_JOB_ID
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$target"
cmp "$0" <(git show "$1:provenance/tools/sparc_weighted.sbatch")
cp "$0" "$target/job.sbatch"
cd "$target"
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/sparc_weighted.py" > sparc_weighted.py
git -C "$repo" show "$1:provenance/tools/sparc_flex.py" > sparc_flex.py
git -C "$repo" show "$1:provenance/tools/sparc_steady.py" > sparc_steady.py
git -C "$repo" show "$1:provenance/results/sparc_beams_1753847/products/pairs.csv" > pairs.csv
git -C "$repo" show "$1:provenance/results/sparc_steady_1756543/rings.csv" > prior.csv
cp "$base/analysis/sparc_bounded_1756579/bounded.csv" .
cat > parents.sha256 <<'EOF'
2b79aa051705a1d7ce738b36c51a914b4e484d45cf0068df8b0dc5d0a4b309c4  bounded.csv
25db9f80e6b3075928538b256988ce5ff40dbeb80e2b80680714dd0a83fabadf  pairs.csv
5bd4914bad36e717b5b4fb92070cbd5e48ae223686b8e3b504de41b8ab481df5  prior.csv
EOF
sha256sum -c --status parents.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB sparc_weighted.py > summary.txt
sha256sum -c --status parents.sha256
sha256sum sparc_weighted.py sparc_flex.py sparc_steady.py > sources.sha256
sha256sum job.sbatch sources.sha256 parents.sha256 revision.txt weighted.csv ranges.csv summary.txt > results.sha256
echo DIAGNOSTIC_ONLY > COMPLETE
