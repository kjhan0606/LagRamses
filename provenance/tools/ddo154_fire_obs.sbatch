#!/bin/bash
#SBATCH --job-name=rar-ddo-fobs
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_fire_obs_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_fire_obs_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo154_fire_obs.sbatch)
out=$base/analysis/ddo154_fire_obs_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
echo 'Compare frozen DDO 154 models with the published Iorio table. No snapshots or backups. 512 MiB allowance.' >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/ddo154_fire_obs.py >task.py
d=ddo154_fire_1798998
show results/$d/curves.csv >curves.csv
show results/$d/artifacts.sha256 |grep '  curves.csv$' |sha256sum --strict --status -c -
show results/ddo154_observed_1778230/iorio.txt >iorio.txt
show results/ddo154_order_1798678/inputs.sha256 |grep '  iorio.txt$' |sha256sum --strict --status -c -
show results/ddo154_order_1798678/observations.csv >observations.csv
show results/ddo154_order_1798678/artifacts.sha256 |grep '  observations.csv$' |sha256sum --strict --status -c -
sha256sum revision.txt job.sbatch policy.txt task.py curves.csv iorio.txt observations.csv >inputs.sha256
export MPLCONFIGDIR="$out/mpl"
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 policy.txt summary.json scores.csv speeds.pdf speeds.png >artifacts.sha256
echo DDO154_FIRE_OBS_VERIFIED >COMPLETE
