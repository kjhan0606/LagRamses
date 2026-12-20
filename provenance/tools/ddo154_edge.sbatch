#!/bin/bash
#SBATCH --job-name=rar-ddo-edge
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:40:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_edge_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_edge_%j.err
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
cmp "$0" <(show tools/ddo154_edge.sbatch)
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo154_edge_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 268435456
echo "Static DDO 154 fields with outer HI sensitivity and two distances. No dumps or backups. 256 MiB budget." >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
show results/ddo154_gas_fixed_1798284/inputs.sha256 >parent_inputs.sha256
for name in ddo154_gas_structure ngc2403_fr02_periodic_boxes analyze_qumond_spherical_reference;do
    show tools/$name.py >"$name.py"
done
for f in star_profile_code.dat hi_profile_code.dat source_contract.json;do
    show results/ddo154_fixed_source_inputs_20261202/$f >"$f"
done
show tools/ddo154_edge.py >task.py
show tools/ddo154_acceleration.py >ddo154_acceleration.py
show results/ddo154_observed_1778230/iorio.txt >iorio.txt
show results/ddo154_photometric_halo_20261203/summary.json >halo.json
show results/ddo154_algebraic_1778186/ring_fields.json >ring_fields.json
show results/ddo154_acceleration_1797969/summary.json >expected.json
grep -E '  (iorio.txt|expected.json|halo.json|ring_fields.json|ddo154_acceleration.py|ddo154_gas_structure.py|ngc2403_fr02_periodic_boxes.py|analyze_qumond_spherical_reference.py|star_profile_code.dat|hi_profile_code.dat|source_contract.json)$' parent_inputs.sha256 >sources.sha256
test "$(wc -l <sources.sha256)" = 11
sha256sum --strict --status -c sources.sha256
show tools/ddo154_hi_annuli.py >ddo154_hi_annuli.py
show results/ddo154_hi_annuli_1595549/maps.sha256 >maps.sha256
show results/ddo154_hi_annuli_1595549/annuli.csv >reference.csv
for f in DDO154_NA_X0_P_R.FITS DDO154_R_X0_P_R.FITS;do
    ln -s "/home/kjhan/BackUP/rar/data/littlethings/ddo154/$f" .
done
sha256sum --strict --status -c maps.sha256
show results/ddo154_order_ml_1798691/fields.csv >original.csv
show results/ddo154_order_ml_1798691/artifacts.sha256 |awk '$2=="fields.csv"{print $1"  original.csv"}'|sha256sum --strict --status -c -
sha256sum job.sbatch revision.txt *.py *.FITS maps.sha256 reference.csv original.csv policy.txt *.dat parent_* sources.sha256 *.json iorio.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -sBu task.py >progress.txt
grep -Fxq DDO154_EDGE_VERIFIED progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 summary.json progress.txt edges.csv fields.csv >artifacts.sha256
echo DDO154_EDGE_VERIFIED >COMPLETE
