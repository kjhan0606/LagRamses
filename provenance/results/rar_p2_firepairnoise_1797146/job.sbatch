#!/bin/bash
#SBATCH --job-name=rar-p2-firepairnoise
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firepairnoise_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firepairnoise_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_p2_firepairnoise.sbatch)
out=$base/rar_p2_firepairnoise_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Noise in projected FIRE velocity and brightness maps. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
dir=$base/rar_p2_firephoto_1797123
for h in inputs artifacts;do cmp "$dir/$h.sha256" <(show results/rar_p2_firephoto_1797123/$h.sha256);done
(cd "$dir";grep -Fxq FIRE_PHOTOMETRY_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$dir"/{native.py,stencil.py,reference.py,extended.csv,projected.csv,comparisons.csv,force_checks.csv,views.csv} .
cp "$dir"/task.py photo.py
ln -s "$dir"/maps.npz .
ln -s "$dir"/m11b_native.npz .
cmp "$dir"/inputs.sha256 <(show results/rar_p2_firephoto_1797123/inputs.sha256)
obs=$base/rar_p2_fireobs_1797138
cmp "$obs"/artifacts.sha256 <(show results/rar_p2_fireobs_1797138/artifacts.sha256)
(cd "$obs";grep -Fxq FIRE_NOISE_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$obs"/trials.csv .
sed '/^with np.load("m11b_native.npz"/,$d' "$obs"/task.py >observation.py
show results/rar_fire_pairs_1797124/candidates.csv >candidates.csv
show tools/rar_p2_firepairnoise.py >task.py
sha256sum *.py *.npz *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq PAIR_NOISE_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt raw.npz summary.csv byview.csv calibration.csv >artifacts.sha256
echo PAIR_NOISE_VERIFIED >COMPLETE
