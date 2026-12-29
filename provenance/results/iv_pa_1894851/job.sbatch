#!/bin/bash
#SBATCH --job-name=rar-iv-pa
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_pa_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_pa_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_pa.sbatch)
id=1894557
stage=20myr
src=$base/runs/iv_live_$id
test "$(cat "$src/revision.txt")" = 3252762d10233a9a34b21fbb2157fdbebeb52f75
grep -Fxq "IV_LIVE_${stage}_VERIFIED" "$src/COMPLETE"
test ! -e "$src/FAILED"
(cd "$src"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cmp "$src/job.sbatch" <(git -C "$repo" show "$(cat "$src/revision.txt"):provenance/tools/iv_live.sbatch")
out=$base/analysis/iv_pa_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 268435456
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Read 128-cubed gas at 20 Myr. No observed velocities or new snapshots or backups." >policy.txt
ref=results/iv_spectrum_1894589
show "$ref/COMPLETE" | grep -Fxq IV_SPECTRUM_live_VERIFIED
show "$ref/spectra_rings.csv" >spectra_rings.csv
show "$ref/artifacts.sha256" | grep '  spectra_rings.csv$' | sha256sum --strict --status -c -
cp "$src/artifacts.sha256" parent.sha256
cmp parent.sha256 <(show "$ref/parent.sha256")
for tool in iv_pa iv_spectrum iv_recover g451_contrast ddo154_live_qumond_seed analyze_qumond_spherical_reference; do
    show "tools/$tool.py" >"$tool.py"
done
for m in weak strong; do
    mkdir "$m"
    cp "$src/$m/final.csv" "$m/"
    (cd "$src/$m"; sha256sum --strict --status -c snapshot.sha256)
    ln -s "$src/$m/output_00001" "$m/"
done
sha256sum *.py *.txt job.sbatch parent.sha256 spectra_rings.csv */final.csv */output_00001/data_00001.h5 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB iv_pa.py
sha256sum --strict --status -c inputs.sha256
cat summary.json
sha256sum job.sbatch revision.txt policy.txt parent.sha256 inputs.sha256 rings.csv contrast.csv summary.json >artifacts.sha256
echo IV_PA_VERIFIED >COMPLETE
