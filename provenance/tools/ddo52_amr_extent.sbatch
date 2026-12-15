#!/bin/bash
#SBATCH --job-name=rar-ddo52-amr
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_amr_extent_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_amr_extent_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ddo52_amr_extent.sbatch")
root=$base/analysis/ddo52_amr_extent_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
for f in ddo52_amr_extent qumond_remap_fft qumond_remap_source paired_composite;do
    git -C "$repo" show "$1:provenance/tools/$f.py" > "$f.py"
done
for name in natural robust;do
    f=${name}_disc_map_code.dat.gz
    git -C "$repo" show "$1:provenance/results/ddo52_disc_map_20261203/$f" > "$f"
done
extra=()
if [[ ${2:-} == --verify ]];then
    git -C "$repo" show "$1:provenance/results/ddo52_amr_extent_1753712/extent.json" > reference.json
    extra=(reference.json)
elif [[ ${2:-} == --native ]];then
    [[ $3 =~ ^[0-9]+$ ]]
    check=$base/analysis/ddo52_amr_extent_$3
    (cd "$check";grep -Fxq COMPLETE COMPLETE;sha256sum -c --status inputs.sha256;sha256sum -c --status results.sha256;grep -q "^Direct comparison passed" analysis.log)
    cmp "$check/revision.txt" revision.txt
    set -- "$1" "$2"
fi
sha256sum *.py *.gz revision.txt job.sbatch "${extra[@]}" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -B ddo52_amr_extent.py "${@:2}" > analysis.log
sha256sum -c --status inputs.sha256
sha256sum extent.json analysis.log inputs.sha256 > results.sha256
echo COMPLETE > COMPLETE
