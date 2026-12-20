#!/bin/bash
#SBATCH --job-name=rar-fire-qplane
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_qplane_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_qplane_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
[[ $rev =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(show tools/rar_fire_qplane.sbatch)
out=$base/analysis/rar_fire_qplane_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Blind m11q tests using archived mock signals and control apertures. No target spectra, simulations or snapshots. 1 GiB disk allowance.' >policy.txt
d=$base/analysis/rar_fire_qtest_1795691
cmp "$d/artifacts.sha256" <(show results/rar_fire_qtest_1795691/artifacts.sha256)
(cd "$d";grep -Fxq J124433_M11Q_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for f in "$d"/*.py "$d"/{hosts.txt,profile.csv,rings.csv,summary.csv,DR1*.csv,contract.json,draws.npz,stellar.csv,DR1_counts,DR1_images,weights.npz,placements.csv,observed.npz,summary.json,split.json,scores.csv,aggregate.csv};do
    ln -s "$f" .
done
while read -r host;do ln -s "$d/$host" .; done <hosts.txt
src=$base/analysis/rar_fire_qring_1796134
(cd "$src";grep -Fxq M11Q_RING_FORCE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cmp "$src/ring.py" <(show tools/rar_fire_qring.py)
cmp "$src/job.sbatch" <(show tools/rar_fire_qring.sbatch)
cp "$src/rings.npz" .
show tools/rar_fire_qplane.py >paired.py
show results/rar_fire_qpair_1795739/paired.csv >previous.csv
show results/rar_fire_qpair_1795739/paired.json >previous.json
sha256sum rings.npz "$src/artifacts.sha256" paired.py previous.csv previous.json job.sbatch revision.txt policy.txt "$d"/{inputs.sha256,artifacts.sha256} >inputs.sha256
export MPLCONFIGDIR=$out/mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB paired.py >progress.txt
sha256sum --strict --status -c inputs.sha256
cmp native.csv "$d/native.csv"
grep -q M11Q_PLANES_PAIRED progress.txt
sha256sum paired.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt response_delta.csv plane_scores.csv plane_means.csv >artifacts.sha256
echo J124433_M11Q_PLANES_VERIFIED >COMPLETE
