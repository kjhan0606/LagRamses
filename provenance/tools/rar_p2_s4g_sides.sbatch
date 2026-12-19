#!/bin/bash
#SBATCH --job-name=rar-p2-s4gsides
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_s4g_sides_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_s4g_sides_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p2_s4g_sides.sbatch")
out=$base/rar_p2_s4g_sides_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
module purge
cp "$0" job.sbatch
echo "$rev" > revision.txt
for name in rar_p2_s4g_sides rar_paper2_wallaby_hi_radial rar_paper2_wallaby_optical_geometry; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
phot=$base/rar_p2_s4g5088_1789637
stress=$base/rar_p2_gz_stress_1789595
for d in "$phot" "$stress"; do
    (cd "$d"; test -f COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
cp "$phot"/{summary.json,gas_profiles.csv,merged_audit.csv,merged_manifest.csv,manifest.csv,source_metadata.csv} .
cp "$stress"/{optical.csv,xsc_matches.csv} .
ln -s "$base/rar_p2_dr2h_chancount_1773200/channel_count" .
echo "S4G and optical geometry, H I integrated intensity and channel counts only. No velocities, snapshots or backups." > policy.txt
sha256sum job.sbatch revision.txt policy.txt *.py *.csv summary.json > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB rar_p2_s4g_sides.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 sides.csv overview.csv > artifacts.sha256
echo DR2H_S4G_SIDES_MEASURED > COMPLETE
