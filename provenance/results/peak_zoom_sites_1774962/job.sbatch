#!/bin/bash
#SBATCH --job-name=rar-zoom-sites
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_sites_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_sites_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_zoom_sites.sbatch")
out=$base/analysis/peak_zoom_sites_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_zoom_sites.py" > check.py
for src in peak_parent_sites_1773452 peak_site_motion_1774936;do
    d=$base/analysis/$src
    cmp "$d/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/$src/artifacts.sha256")
    (cd "$d";sha256sum --strict --status -c artifacts.sha256)
done
cp "$base/analysis/peak_parent_sites_1773452/sites.npz" .
cp "$d/motion.npz" .
ln -s "$base/initial_conditions/peak_parent_music_1772889" music
grep -E '  (sites.npz|music/[ql]/ics/level_008/ic_deltab)$' "$d/inputs.sha256" > source.sha256
test "$(wc -l < source.sha256)" -eq 3
sha256sum --strict --status -c source.sha256
sha256sum sites.npz motion.npz check.py job.sbatch revision.txt music/{q,l}/ics/level_008/ic_deltab > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB check.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 source.sha256 catalog.tsv pilot.tsv summary.json > artifacts.sha256
echo REGISTERED_SITES > COMPLETE
