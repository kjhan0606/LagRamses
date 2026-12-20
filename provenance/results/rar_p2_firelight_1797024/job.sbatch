#!/bin/bash
#SBATCH --job-name=rar-p2-firelight
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firelight_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firelight_%j.err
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
cmp "$0" <(show tools/rar_p2_firelight.sbatch)
out=$base/rar_p2_firelight_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Matched and mismatched stellar profiles for J124531. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_p2_hicentre_1796964
cmp "$src/artifacts.sha256" <(show results/rar_p2_hicentre_1796964/artifacts.sha256)
(cd "$src";grep -Fxq CENTRE_LIGHT_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$src"/centre.npz .
prev=$base/rar_p2_firebank_1796931
cmp "$prev/artifacts.sha256" <(show results/rar_p2_firebank_1796931/artifacts.sha256)
(cd "$prev";grep -Fxq FIRE_BANK_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
for f in "$prev"/*.py "$prev"/{m11i.npz,m11e.npz,force.npz,operator.npz,DR1-contract.json,DR1-draws.npz,contributions.csv};do
  [[ ${f##*/} == task.py ]] || ln -s "$f" .
done
alt=$base/rar_p2_firestar_1797020
cmp "$alt/artifacts.sha256" <(show results/rar_p2_firestar_1797020/artifacts.sha256)
(cd "$alt";grep -Fxq STELLAR_FORCE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$alt/forces.npz" .
show results/rar_p2_firecore_1796988/predict.py >predict.py
show results/rar_p2_firecore_1796988/trials.csv >baseline.csv
show tools/rar_p2_firerings.py | sed '/^# Circular quantities/,$d' >rings.py
show tools/rar_p2_firelight.py >task.py
sha256sum *.py *.npz *.csv *.json revision.txt job.sbatch policy.txt "$src/artifacts.sha256" >inputs.sha256
export MPLCONFIGDIR=$out/mpl
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq STELLAR_LIGHT_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt rates.csv profiles.csv trials.csv prediction.npz >artifacts.sha256
echo STELLAR_LIGHT_VERIFIED >COMPLETE
