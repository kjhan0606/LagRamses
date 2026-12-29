#!/bin/bash
#SBATCH --job-name=rar-iv-spectrum
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_spectrum_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_spectrum_%j.err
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
cmp "$0" <(show tools/iv_spectrum.sbatch)
case $mode in
 injection) id=1894544; stage=first ;;
 live)
    id=1894557; stage=20myr
    verified=$base/analysis/iv_spectrum_${3:?injection ID}
    grep -Fxq IV_SPECTRUM_injection_VERIFIED "$verified/COMPLETE"
    cmp "$0" "$verified/job.sbatch"
    (cd "$verified"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    test "$(cat "$verified/revision.txt")" = "$rev" ;;
 *) exit 2 ;;
esac
src=$base/runs/iv_live_$id
test "$(cat "$src/revision.txt")" = 3252762d10233a9a34b21fbb2157fdbebeb52f75
grep -Fxq "IV_LIVE_${stage}_VERIFIED" "$src/COMPLETE"
test ! -e "$src/FAILED"
(cd "$src"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cmp "$src/job.sbatch" <(show tools/iv_live.sbatch)
out=$base/analysis/iv_spectrum_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 268435456
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$id $mode ${3:-none}" >parent.txt
echo "Read archived gas fields. No real spectra, snapshots or backups. Synthetic cubes stay in memory." >policy.txt
cp "$src"/{delta.json,artifacts.sha256} .
mv artifacts.sha256 parent.sha256
for tool in iv_spectrum iv_recover g451_contrast ddo154_live_qumond_seed analyze_qumond_spherical_reference; do
    show "tools/$tool.py" >"$tool.py"
done
for m in weak strong halo; do
    mkdir "$m"
    cp "$src/$m"/{initial.csv,final.csv,report.json} "$m/"
    if [[ $mode = live ]]; then
        (cd "$src/$m"; sha256sum --strict --status -c snapshot.sha256)
        ln -s "$src/$m/output_00001" "$m/"
    fi
done
sha256sum *.py *.txt job.sbatch delta.json parent.sha256 */*.csv */*.json >inputs.sha256
if [[ $mode = injection ]]; then
    ln -s "$src/ic" ic
    sha256sum ic/ic_* >>inputs.sha256
else
    sha256sum */output_00001/data_00001.h5 >>inputs.sha256
fi
/home/kjhan/miniconda3/bin/python -sB iv_recover.py "$mode"
sha256sum --strict --status -c inputs.sha256
cat recovery.csv
sha256sum job.sbatch revision.txt parent.txt policy.txt parent.sha256 inputs.sha256 recovery.csv spectra_rings.csv >artifacts.sha256
echo "IV_SPECTRUM_${mode}_VERIFIED" >COMPLETE
