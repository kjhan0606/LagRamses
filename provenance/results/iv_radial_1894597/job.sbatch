#!/bin/bash
#SBATCH --job-name=rar-iv-radial
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_radial_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_radial_%j.err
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
cmp "$0" <(show tools/iv_radial.sbatch)
case $mode in
 first) id=1894544 ;;
 20myr) id=1894557 ;;
 *) exit 2 ;;
esac
src=$base/runs/iv_live_$id
test "$(cat "$src/revision.txt")" = 3252762d10233a9a34b21fbb2157fdbebeb52f75
grep -Fxq "IV_LIVE_${mode}_VERIFIED" "$src/COMPLETE"
test ! -e "$src/FAILED"
(cd "$src"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cmp "$src/job.sbatch" <(show tools/iv_live.sbatch)
out=$base/analysis/iv_radial_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 268435456
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$id $mode" >parent.txt
echo "Read identical gas ICs and native ring measurements. No new snapshots or backups." >policy.txt
cp "$src/artifacts.sha256" parent.sha256
cp "$src"/{seed.json,star_profile_code.dat,halo_density_code.dat} .
ln -s "$src/ic" ic
show tools/iv_radial.py >iv_radial.py
for tool in iv_live g451_contrast ddo154_live_qumond_seed analyze_qumond_spherical_reference; do
    cp "$src/$tool.py" .
    cmp "$tool.py" <(show "tools/$tool.py")
done
for m in weak strong halo; do
    mkdir "$m"
    cp "$src/$m"/{initial.csv,final.csv,report.json} "$m/"
done
sha256sum *.py *.txt job.sbatch parent.sha256 *.dat seed.json */*.csv */*.json ic/ic_* >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB iv_radial.py "$mode"
sha256sum --strict --status -c inputs.sha256
cat summary.json
sha256sum job.sbatch revision.txt parent.txt policy.txt parent.sha256 inputs.sha256 response.csv summary.json >artifacts.sha256
echo "IV_RADIAL_${mode}_VERIFIED" >COMPLETE
