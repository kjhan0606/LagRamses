#!/bin/bash
#SBATCH --job-name=rar-ddo-match
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_gas_match_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_gas_match_%j.err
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
cmp "$0" <(show tools/ddo154_gas_match.sbatch)
out=$base/analysis/ddo154_gas_match_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 268435456
echo "Periodic DDO 154 static reference fields. No snapshots or backups. 256 MiB budget." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
mkdir parent
for f in COMPLETE artifacts.sha256 revision.txt policy.txt job.sbatch inputs.sha256 summary.json progress.txt source.csv fields.csv responses.csv;do
    show results/ddo154_gas_structure_1798244/$f >parent/$f
done
(cd parent;grep -Fxq DDO154_GAS_STRUCTURE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
show tools/ddo154_acceleration.py >ddo154_acceleration.py
show tools/ddo154_gas_match.py >task.py
show results/ddo154_observed_1778230/iorio.txt >iorio.txt
show results/ddo154_photometric_halo_20261203/summary.json >halo.json
show results/ddo154_algebraic_1778186/ring_fields.json >ring_fields.json
show results/ddo154_acceleration_1797969/summary.json >expected.json
echo '38eabb5f0556a5b519613bf1e444ac3857054c641b9c1b09eab679b108e7bc4d  ring_fields.json' |sha256sum --strict -c -
echo '203c7398ea8b0eee70d5d8d2855595e543512d5cf14d751f290b1376c73b5853  iorio.txt' |sha256sum --strict -c -
sha256sum job.sbatch revision.txt *.py policy.txt parent/* *.json iorio.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 summary.json matched.csv fits.csv task.py >artifacts.sha256
echo DDO154_GAS_MATCH_VERIFIED >COMPLETE
