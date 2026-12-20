#!/bin/bash
#SBATCH --job-name=rar-p2-wallpsf
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallpsf_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallpsf_%j.err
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
cmp "$0" <(show tools/rar_p2_wallpsf.sbatch)
out=$base/rar_p2_wallpsf_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'WALLABY DR1 and DR2H photometric selection. Circular predictions only. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_p2_firebank_1796931
cmp "$src/artifacts.sha256" <(show results/rar_p2_firebank_1796931/artifacts.sha256)
(cd "$src";grep -Fxq FIRE_BANK_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
for file in fixed.py selection.csv force.npz operator.npz DR{1,2H}-contract.json DR{1,2H}-draws.npz;do
   ln -s "$src/$file" .
done
prev=$base/rar_p2_gain_1796469
cmp "$prev/artifacts.sha256" <(show results/rar_p2_gain_1796469/artifacts.sha256)
(cd "$prev";grep -Fxq MAP_RESPONSE_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for file in DR1_counts DR1_images rings.csv sphere.py ngc2403_fr02_periodic_boxes.py rar_paper2_wallaby_force.py radial.py transfer.py instrument.py rar_paper2_wallaby_hi_radial.py rar_paper2_wallaby_optical_geometry.py;do
   ln -s "$prev/$file" .
done
cp "$prev"/DR1*.csv .
show results/rar_p2_wallmatches_1797243/predictions.csv >old.csv
show tools/rar_p2_wallpsf.py >task.py
sha256sum *.py *.npz *.csv *.json revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq J124433_PSF_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt predictions.csv support.csv >artifacts.sha256
echo J124433_PSF_VERIFIED >COMPLETE
