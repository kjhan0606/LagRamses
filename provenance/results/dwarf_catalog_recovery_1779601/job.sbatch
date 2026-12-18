#!/bin/bash
#SBATCH --job-name=rar-dwarf-graph-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_graph_test_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_graph_test_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/test_dwarf_catalog_recovery_graph.sbatch")
out=$base/analysis/dwarf_graph_test_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{test_dwarf_catalog_recovery_graph.py,dwarf_catalog_recovery_router.sbatch,dwarf_catalog.sbatch,dwarf_trace_all.sbatch,dwarf_overlap.sbatch,dwarf_pair_check.sbatch,dwarf_zoom_regions.sbatch,dwarf_aperture.sbatch,dwarf_zoom_screen.sbatch} | tar xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -IsB provenance/tools/test_dwarf_catalog_recovery_graph.py > result.txt
grep -Fxq DWARF_RECOVERY_GRAPH_TEST_PASSED result.txt
sha256sum job.sbatch revision.txt provenance/tools/*.py provenance/tools/*.sbatch > inputs.sha256
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 result.txt > artifacts.sha256
echo DWARF_RECOVERY_GRAPH_VERIFIED > COMPLETE
