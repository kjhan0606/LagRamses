#!/bin/bash
#SBATCH --job-name=rar-p2-s4g5088
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_s4g5088_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_s4g5088_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p2_s4g5088.sbatch")
out=$base/rar_p2_s4g5088_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
module purge
cp "$0" job.sbatch
echo "$rev" > revision.txt
for name in rar_p2_s4g5088 rar_paper2_wallaby_hi_radial rar_paper2_wallaby_optical_geometry; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
hi=$base/rar_p2_hi43_1789516
(cd "$hi"; grep -Fxq DR2H_HI43_MEASURED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$hi"/{merged_audit,merged_manifest,manifest,source_metadata}.csv .
ln -s "$base/rar_p2_dr2h_chancount_1773200/channel_count" .
cp /home/kjhan/BackUP/rar/data/mhongoose/w1_screen/s4g.csv .
echo '335fcd9da6ff23c96b9671554bd98edbe8a719f9ffbde1a19acec81bf4da9357  s4g.csv' | sha256sum --strict --status -c -
for path in P1/NGC5088.phot.1.fits P2/NGC5088.1.final_mask.fits P3/NGC5088.1fx2a_noclean_fin.dat; do
    url=https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC5088/$path
    echo "$url" >> urls.txt
    curl --proto '=https' --proto-redir '=https' -fsSL --max-time 90 --max-filesize 67108864 "$url" -o "${path##*/}"
done
echo 'S4G photometry, integrated H I intensity and channel counts only. No velocities, simulation snapshots or backups.' > policy.txt
sha256sum job.sbatch revision.txt policy.txt urls.txt *.py *.csv NGC5088.* > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB rar_p2_s4g5088.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 gas_fits.csv gas_profiles.csv coverage.csv summary.json > artifacts.sha256
echo DR2H_S4G5088_MEASURED > COMPLETE
