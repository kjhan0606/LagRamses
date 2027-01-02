#!/bin/bash
#SBATCH --job-name=rar-g451-gas-gravity
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_gas_gravity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_gas_gravity_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
src=$base/analysis/g451_plane_terms_1924148
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_CPUS_PER_TASK == 1 ]]
show(){ git -C "$repo" show "$rev:provenance/results/$1"; }
folder=g451_plane_terms_1924148
cmp "$0" <(show "$folder/ratios.sbatch")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_gas_gravity_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
(cd "$src"
 test ! -e FAILED
 grep -Fxq G451_PLANE_TERMS_VERIFIED COMPLETE
 grep -Fxq 12b634cb59641dc180083859afcd6c98e0e655ea revision.txt
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
sha256sum "$src"/{revision.txt,COMPLETE,artifacts.sha256,inputs.sha256,parents.sha256,*/medians.npz,*/fractions.json} >parents.sha256
mkdir "$folder"
for f in ratios.py verify.py plot.py;do show "$folder/$f" >"$folder/$f";done
for stage in step621 z39;do
    name=g451_plane_scan_1924027/measured/$stage
    mkdir -p "$name"
    show "$name/samples.npz" >"$name/samples.npz"
    cmp "$name/samples.npz" "$src/$stage/native.npz"
done
export MPLCONFIGDIR="$out/mpl"
python=/home/kjhan/miniconda3/bin/python
"$python" -IsB "$folder/verify.py" "$src" >fractions.csv
"$python" -IsB "$folder/ratios.py" "$src" >ratios.json
"$python" -IsB "$folder/plot.py" .
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 "$folder"/*.py fractions.csv ratios.json g451_signs.pdf g451_signs.png >artifacts.sha256
echo G451_GAS_GRAVITY_VERIFIED >COMPLETE
