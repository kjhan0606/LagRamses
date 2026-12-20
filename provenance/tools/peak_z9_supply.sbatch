#!/bin/bash
#SBATCH --job-name=rar-z9-supply
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_supply_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_supply_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=q
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_supply.sbatch)
out=$base/analysis/peak_z9_supply_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Gas mass and velocity-gradient sensitivity. Mode $mode. No simulation, snapshots or backups. 1 GiB allowance." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in peak_z9_supply peak_z9_peaks peak_z9_flow lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show tools/$name.py >"$name.py"
done
show results/peak_qpp_fields_1790387/summary.json >zoom.json
src=$base/analysis/peak_z9_peaks_1797720
(cd "$src";grep -Fxq 'Z9_PEAKS_VERIFIED q' COMPLETE
 cmp artifacts.sha256 <(show results/peak_z9_peaks_1797720/artifacts.sha256)
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cmp peak_z9_peaks.py "$src/peak_z9_peaks.py"
cmp peak_z9_flow.py "$src/peak_z9_flow.py"
cp "$src/summary.json" peaks.json
cp "$src/catalogue.npz" .
ln -s "$(realpath "$src/q")" q
(cd q;grep -Fxq 'PARENT_Z9_VERIFIED q' COMPLETE
 grep -Fxq 1795165 jobid.txt
 cmp artifacts.sha256 <(show results/peak_z9_wide_1795165/artifacts.sha256)
 sha256sum --strict --status -c inputs.sha256 logs.sha256 artifacts.sha256)
sha256sum job.sbatch revision.txt policy.txt *.py zoom.json peaks.json catalogue.npz q/{artifacts,logs,inputs}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB peak_z9_supply.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 summary.json >artifacts.sha256
echo Z9_SUPPLY_VERIFIED >COMPLETE
