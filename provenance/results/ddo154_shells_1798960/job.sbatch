#!/bin/bash
#SBATCH --job-name=rar-ddo-shells
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_shells_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_shells_%j.err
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
cmp "$0" <(show tools/ddo154_shells.sbatch)
out=$base/analysis/ddo154_shells_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
echo 'Spherical halo comparison on existing force tables. DDO 154 input-profile fields only. No measured rotation, no snapshots or backups. 512 MiB allowance.' >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/ddo154_shells.py >task.py
for spec in angst_core_1798949/fits.csv ddo154_order_ml_1798691/fields.csv;do
    key=${spec%/*}
    f=${spec##*/}
    mkdir -p "$key"
    show results/"$spec" >"$spec"
    show results/"$key"/artifacts.sha256 |awk -v f="$f" -v k="$key" '$2==f{print $1"  "k"/"f}'|sha256sum --strict --status -c -
done
export MPLCONFIGDIR="$out/mpl"
sha256sum revision.txt job.sbatch policy.txt task.py */*.csv >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 policy.txt summary.json trials.csv radial.csv residuals.pdf residuals.png >artifacts.sha256
echo DDO154_SHELLS_VERIFIED >COMPLETE
