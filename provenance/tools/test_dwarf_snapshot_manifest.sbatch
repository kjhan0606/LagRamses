#!/bin/bash
#SBATCH --job-name=rar-dwarf-manifest-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_manifest_test_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_manifest_test_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/test_dwarf_snapshot_manifest.sbatch")
out=$base/analysis/dwarf_manifest_test_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
for p in dwarf_snapshot_manifest test_dwarf_snapshot_manifest; do
    git -C "$repo" show "$rev:provenance/tools/$p.py" > "$p.py"
done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB test_dwarf_snapshot_manifest.py > result.txt
grep -Fxq DWARF_SNAPSHOT_MANIFEST_TEST_PASSED result.txt
sha256sum job.sbatch revision.txt *.py > inputs.sha256
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 result.txt > artifacts.sha256
echo DWARF_SNAPSHOT_MANIFEST_TEST_VERIFIED > COMPLETE
