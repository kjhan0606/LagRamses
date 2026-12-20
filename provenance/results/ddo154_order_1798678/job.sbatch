#!/bin/bash
#SBATCH --job-name=rar-ddo-order
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_order_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_order_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo154_order.sbatch)
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo154_order_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
echo "Read archived DDO 154 ring fields and kinematics only. No dumps or backups. 128 MiB budget." >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
for f in forces.csv inputs.sha256 artifacts.sha256;do
    show results/ddo154_gas_fixed_1798284/$f >"parent_$f"
done
cp parent_forces.csv forces.csv
grep -E '  (forces.csv|inputs.sha256)$' parent_artifacts.sha256 |sed 's/  inputs.sha256/  parent_inputs.sha256/' |sha256sum --strict --status -c -
show tools/ddo154_order.py >task.py
show tools/ddo154_acceleration.py >ddo154_acceleration.py
show results/ddo154_observed_1778230/iorio.txt >iorio.txt
show results/ddo154_photometric_halo_20261203/summary.json >halo.json
show results/ddo154_algebraic_1778186/ring_fields.json >ring_fields.json
show results/ddo154_acceleration_1797969/summary.json >expected.json
grep -E '  (iorio.txt|expected.json|halo.json|ring_fields.json|ddo154_acceleration.py)$' parent_inputs.sha256 >sources.sha256
test "$(wc -l <sources.sha256)" = 5
sha256sum --strict --status -c sources.sha256
sha256sum job.sbatch revision.txt *.py policy.txt forces.csv parent_* sources.sha256 *.json iorio.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 summary.json predictions.csv observations.csv scores_order.csv >artifacts.sha256
echo DDO154_ORDER_VERIFIED >COMPLETE
