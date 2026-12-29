#!/bin/bash
#SBATCH --job-name=rar-iv-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_budget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_budget_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_budget.sbatch)
src=$base/runs/iv_live_1894557
test "$(cat "$src/revision.txt")" = 3252762d10233a9a34b21fbb2157fdbebeb52f75
test ! -e "$src/FAILED"
cmp "$src/job.sbatch" <(show tools/iv_live.sbatch)
case $mode in
 weak) models=weak ;;
 all)
    grep -Fxq IV_LIVE_20myr_VERIFIED "$src/COMPLETE"
    (cd "$src"; sha256sum --strict --status -c artifacts.sha256)
    models="weak strong halo" ;;
 *) exit 2 ;;
esac
(cd "$src"; sha256sum --strict --status -c inputs.sha256)
out=$base/analysis/iv_budget_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 268435456
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "1894557 $mode" >parent.txt
echo "Endpoint diagnostic with density interpolation. No new snapshots or backups." >policy.txt
cp "$src/inputs.sha256" parent.sha256
cp "$src"/{seed.json,star_profile_code.dat,halo_density_code.dat} .
ln -s "$src/ic" ic
show tools/iv_budget.py >iv_budget.py
for tool in iv_live g451_contrast ddo154_live_qumond_seed analyze_qumond_spherical_reference; do
    cp "$src/$tool.py" .
    cmp "$tool.py" <(show "tools/$tool.py")
done
for m in $models; do
    mkdir "$m"
    (cd "$src/$m"; sha256sum --strict --status -c snapshot.sha256)
    cp "$src/$m"/{initial.csv,final.csv,report.json,run.log} "$m/"
    ln -s "$src/$m/output_00001" "$m/"
done
sha256sum *.py *.txt job.sbatch parent.sha256 *.dat seed.json */*.csv */*.json */run.log ic/ic_* */output_00001/data_00001.h5 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB iv_budget.py "$mode"
sha256sum --strict --status -c inputs.sha256
cat budget.json terms.csv
sha256sum job.sbatch revision.txt parent.txt policy.txt parent.sha256 inputs.sha256 terms.csv budget.json >artifacts.sha256
echo "IV_BUDGET_${mode}_VERIFIED" >COMPLETE
