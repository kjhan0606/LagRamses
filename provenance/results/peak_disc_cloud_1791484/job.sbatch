#!/bin/bash
#SBATCH --job-name=rar-disc-cloud
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=01:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_cloud_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_cloud_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/peak_disc_cloud.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/analysis/peak_disc_cloud_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
mkdir inputs
archive=provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512
reference=provenance/results/ngc2403_ml_newton_1284238
for name in star_profile_code.dat hi_profile_code.dat source_contract.json; do
    git -C "$repo" show "$revision:$archive/$name" > "inputs/$name"
done
git -C "$repo" show "$revision:$reference/summary.json" > inputs/units.json
git -C "$repo" show "$revision:provenance/results/peak_disc_spacing_1781435/curves.csv" >inputs/base.csv
for f in peak_disc_cloud ngc2403_fr02_periodic_boxes ngc2403_radial_contrast;do
    git -C "$repo" show "$revision:provenance/tools/$f.py" > "$f.py"
done
cp "$0" job.sbatch
echo "$revision" > revision.txt
mode=${2:-standard}
case "$mode" in
    standard) sizes="512 and 1024" ;;
    fine) test "$SLURM_MEM_PER_NODE" -ge 49152; sizes=2048 ;;
    *) exit 2 ;;
esac
echo "Static disc in a periodic 64 kpc box. $sizes cells per side. No snapshots or backup. free=$free" > output_policy.txt
sha256sum inputs/* *.py job.sbatch revision.txt output_policy.txt > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_disc_cloud.py "$mode"
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt output_policy.txt inputs.sha256 curves.csv summary.json > artifacts.sha256
echo DISC_CLOUD_VERIFIED > COMPLETE
