#!/bin/bash
#SBATCH --job-name=rar-dr2h-hi43
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_hi43_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_hi43_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p2_hi43.sbatch")
out=$base/rar_p2_hi43_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
module purge
cp "$0" job.sbatch
echo "$rev" > revision.txt
for name in rar_p2_hi43 rar_paper2_wallaby_hi_radial rar_paper2_wallaby_optical_geometry; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
for path in rar_p2_dr2h_optical_1769304/{merged_manifest,merged_audit,footprint}.csv \
    wallaby_dr2h_paper2_frame/source_metadata.csv rar_p2_dr2h_chancount_1773200/manifest.csv \
    rar_p2_dr2h_profiles_1773173/geometry_summary.csv rar_p2_dr2h_hi_1773203/hi_summary.csv \
    rar_p2_dr2h_select_1773332/decisions.csv; do
    git -C "$repo" show "$rev:provenance/results/$path" > "${path##*/}"
done
ln -s "$base/rar_p2_dr2h_chancount_1773200/channel_count" .
echo "Integrated intensity and channel count only. No spectra, velocity data, simulation dumps or backups." > policy.txt
sha256sum job.sbatch revision.txt policy.txt *.py *.csv > inputs.sha256
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB rar_p2_hi43.py > progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 progress.txt summary.json audit.csv orientations.csv fits.csv profiles.csv > artifacts.sha256
echo DR2H_HI43_MEASURED > COMPLETE
