#!/bin/bash
#SBATCH --job-name=rar-zoom-change
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_changes_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_changes_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_zoom_changes.sbatch")
out=$base/analysis/peak_zoom_changes_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
early=$base/analysis/peak_zoom_sites_1774962
late=$base/analysis/peak_parent_sites_1774590
(cd "$early";grep -Fxq REGISTERED_SITES COMPLETE;sha256sum -c --strict --status artifacts.sha256 inputs.sha256)
(cd "$late";grep -Fxq evolve_VERIFIED COMPLETE;sha256sum -c --strict --status artifacts.sha256 inputs.sha256)
cmp "$early/sites.npz" "$late/sites.npz"
cmp "$early/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_zoom_sites_1774962/artifacts.sha256")
git -C "$repo" show "$rev:provenance/tools/peak_zoom_changes.py" > compare.py
cp "$early"/{catalog.tsv,pilot.tsv,sites.npz} "$late/changes.npz" .
cp "$late/summary.json" final.json
sha256sum sites.npz changes.npz compare.py catalog.tsv pilot.tsv final.json > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB compare.py > summary.json
sha256sum -c --strict --status inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json pilot_changes.tsv > artifacts.sha256
echo ZOOM_SITE_CHANGE_VERIFIED > COMPLETE
