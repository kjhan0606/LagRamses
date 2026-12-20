#!/bin/bash
#SBATCH --job-name=rar-p2-firecurve
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firecurve_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firecurve_%j.err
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
cmp "$0" <(show tools/rar_p2_firecurve.sbatch)
out=$base/rar_p2_firecurve_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Rotation and acceleration profiles with annular masses fixed. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_p2_firelight_1797024
cmp "$src/artifacts.sha256" <(show results/rar_p2_firelight_1797024/artifacts.sha256)
(cd "$src";grep -Fxq STELLAR_LIGHT_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$src"/{rates.csv,profiles.csv,prediction.npz} .
show results/rar_p2_firecore_1796988/predict.py >predict.py
prev=$base/rar_p2_firerings_1797007
cmp "$prev/artifacts.sha256" <(show results/rar_p2_firerings_1797007/artifacts.sha256)
(cd "$prev";grep -Fxq HALO_ANNULI_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$prev"/components.npz .
show tools/rar_p2_firecurve.py >task.py
sha256sum task.py predict.py *.csv *.npz revision.txt job.sbatch policy.txt "$src/artifacts.sha256" >inputs.sha256
export MPLCONFIGDIR=$out/mpl
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq PROFILE_SENSITIVITY_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt summary.csv comparison.png comparison.pdf >artifacts.sha256
echo PROFILE_SENSITIVITY_VERIFIED >COMPLETE
