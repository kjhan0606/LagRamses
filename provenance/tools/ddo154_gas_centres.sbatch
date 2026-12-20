#!/bin/bash
#SBATCH --job-name=rar-ddo-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_gas_centres_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_gas_centres_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo154_gas_centres.sbatch)
out=$base/analysis/ddo154_gas_centres_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 268435456
echo "Periodic DDO 154 static reference fields. No snapshots or backups. 256 MiB budget." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
mkdir parent
for f in COMPLETE revision.txt policy.txt job.sbatch inputs.sha256 summary.json progress.txt profiles.csv forces.csv scores_fixed.csv artifacts.sha256;do
    show results/ddo154_gas_fixed_1798284/$f >parent/$f
done
(cd parent;grep -Fxq DDO154_FIXED_GAS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
show tools/ddo154_gas_centres.py >task.py
sha256sum job.sbatch revision.txt task.py policy.txt parent/* >inputs.sha256
export MPLCONFIGDIR="$out/mpl"
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 summary.json response.png response.pdf task.py >artifacts.sha256
echo DDO154_CENTRES_VERIFIED >COMPLETE
