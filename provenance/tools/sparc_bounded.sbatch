#!/bin/bash
#SBATCH --job-name=rar-sparc-bounded
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/sparc_bounded_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/sparc_bounded_%j.err
set -euo pipefail
umask 077
module purge
repo=$PWD
base=/gpfs/kjhan/RAR_QUMOND
target=$base/analysis/sparc_bounded_$SLURM_JOB_ID
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$target"
cmp "$0" <(git show "$1:provenance/tools/sparc_bounded.sbatch")
cp "$0" "$target/job.sbatch"
cd "$target"
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/sparc_bounded.py" > sparc_bounded.py
git -C "$repo" show "$1:provenance/tools/sparc_flex.py" > sparc_flex.py
git -C "$repo" show "$1:provenance/tools/sparc_steady.py" > sparc_steady.py
git -C "$repo" show "$1:provenance/results/sparc_beams_1753847/products/pairs.csv" > pairs.csv
git -C "$repo" show "$1:provenance/results/sparc_steady_1756543/rings.csv" > prior.csv
cat > parents.sha256 <<'EOF'
25db9f80e6b3075928538b256988ce5ff40dbeb80e2b80680714dd0a83fabadf  pairs.csv
5bd4914bad36e717b5b4fb92070cbd5e48ae223686b8e3b504de41b8ab481df5  prior.csv
EOF
sha256sum -c --status parents.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB sparc_bounded.py > summary.txt
sha256sum -c --status parents.sha256
sha256sum sparc_bounded.py sparc_flex.py sparc_steady.py > sources.sha256
sha256sum job.sbatch sources.sha256 parents.sha256 revision.txt bounded.csv ranges.csv summary.txt > results.sha256
echo DIAGNOSTIC_ONLY > COMPLETE
