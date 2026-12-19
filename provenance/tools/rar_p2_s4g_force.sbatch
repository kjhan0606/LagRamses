#!/bin/bash
#SBATCH --job-name=rar-p2-s4gforce
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_s4g_force_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_s4g_force_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p2_s4g_force.sbatch")
out=$base/rar_p2_s4g_force_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
module purge
cp "$0" job.sbatch
echo "$rev" > revision.txt
for name in rar_p2_s4g_force rar_paper2_wallaby_{force,nfw,hi_radial,optical_geometry} ngc2403_fr02_periodic_boxes; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:provenance/results/rar_p2_dr2h_predict_1773349/hmf.csv" > hmf.csv
phot=$base/rar_p2_s4g5088_1789637
sides=$base/rar_p2_s4g_sides_1789836
for d in "$phot" "$sides"; do
    (cd "$d"; test -f COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
cp "$phot"/{NGC5088.1fx2a_noclean_fin.dat,s4g.csv,summary.json,gas_profiles.csv} .
cp "$sides"/{merged_audit.csv,merged_manifest.csv,manifest.csv,source_metadata.csv,optical.csv} .
ln -s "$base/rar_p2_dr2h_chancount_1773200/channel_count" .
echo "NGC 5088 photometry and integrated HI only. No rotation data, snapshots or backups. Conditional halo." > policy.txt
sha256sum job.sbatch revision.txt policy.txt *.py *.csv *.dat summary.json > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=1 MPLCONFIGDIR=$PWD/mpl
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB rar_p2_s4g_force.py > progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 progress.txt hi.csv stars.csv fields.csv local.csv speeds.csv summary.csv > artifacts.sha256
echo DR2H_S4G_FORCE_MEASURED > COMPLETE
