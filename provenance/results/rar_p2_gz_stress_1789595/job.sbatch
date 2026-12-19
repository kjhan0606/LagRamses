#!/bin/bash
#SBATCH --job-name=rar-p2-gzstress
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_gz_stress_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_gz_stress_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p2_gz_stress.sbatch")
out=$base/rar_p2_gz_stress_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
module purge
cp "$0" job.sbatch
echo "$rev" > revision.txt
for name in rar_p2_gz_stress rar_p2_gz_geometry rar_paper2_wallaby_hi_radial rar_paper2_wallaby_optical_geometry; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
sky=$base/rar_p2_gz17_1789531
hi=$base/rar_p2_hi43_1789516
geom=$base/rar_p2_gz_geometry_1789561
for d in "$sky" "$hi" "$geom"; do
    (cd "$d";test -f COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
cp "$geom"/{optical,comparison}.csv .
ln -s "$sky" opt
cp "$hi"/{audit,merged_audit,merged_manifest,manifest,source_metadata}.csv .
git -C "$repo" show "$rev:provenance/results/rar_p2_dr2h_optical_1769304/xsc_matches.csv" > xsc_matches.csv
ln -s "$base/rar_p2_dr2h_chancount_1773200/channel_count" .
echo "SkyMapper imagery, XSC, integrated intensity and channel counts. No spectra, velocity data, simulation dumps or backups." > policy.txt
sha256sum job.sbatch revision.txt policy.txt *.py *.csv opt/images.json > inputs.sha256
export MPLCONFIGDIR=$PWD/mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB rar_p2_gz_stress.py > progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 stress.csv positions.csv coverage.csv > artifacts.sha256
echo DR2H_GZ_STRESS_MEASURED > COMPLETE
