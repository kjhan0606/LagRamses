#!/bin/bash
#SBATCH --job-name=rar-iv-harmonics
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_harmonics_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_harmonics_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/iv_harmonics.sbatch")
shift
test "$#" -gt 0
out=$base/analysis/iv_harmonics_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Read static DDO 154 gravity planes only. No simulation, snapshots or backups. Inputs $*" >policy.txt
show(){ git -C "$repo" show "$rev:provenance/$1"; }
show tools/iv_harmonics.py >iv_harmonics.py
show tools/peak_ddo154_rings.py >peak_ddo154_rings.py
show results/ddo154_force_grid_1753354/ring_fields.json >rings.json
dirs=()
for id in "$@"; do
    [[ $id =~ ^[0-9]+$ ]]
    d=iv_axis_$id
    src=$base/analysis/$d
    grep -Fxq IV_AXIS_FIELDS_SOLVED "$src/COMPLETE"
    cmp "$src/job.sbatch" <(show tools/iv_axis.sbatch)
    cmp "$src/axes.patch" <(show tools/iv_axis.patch)
    name=$(cat "$src/parent.txt")
    [[ $name =~ ^peak_ddo154_tide_[0-9]+$ ]]
    old=$base/analysis/$name
    cmp "$old/artifacts.sha256" <(show results/"$name"/artifacts.sha256)
    cmp "$src/parent.sha256" "$old/artifacts.sha256"
    cmp "$src/source.txt" "$old/source.txt"
    for dir in "$src" "$old"; do
        (cd "$dir"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 planes.sha256 inputs.sha256)
        sha256sum "$dir"/{artifacts.sha256,planes.sha256} >>parents.sha256
    done
    mkdir "$d"
    ln -s "$old" "$d/parent"
    ln -s "$src"/{u0,u45,u90,t0,t45,t90,t225}.bin "$src/checks.txt" "$d/"
    dirs+=("$d")
done
sha256sum job.sbatch *.txt *.py rings.json parents.sha256 >inputs.sha256
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB iv_harmonics.py "${dirs[@]}"
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch policy.txt revision.txt parents.sha256 inputs.sha256 harmonics.csv summary.json >artifacts.sha256
echo IV_HARMONICS_VERIFIED >COMPLETE
