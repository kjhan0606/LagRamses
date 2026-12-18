#!/bin/bash
#SBATCH --job-name=rar-1672-grid
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_grid_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_grid_check_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/ngc1672_grid_check_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ngc1672_grid_check.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/ngc1672_grid_check.py" > check.py
for pair in phangs_geometry:1777303 hi_geometry:1777304 infrared_geometry:1777305;do
    g=${pair%:*}
    id=${pair#*:}
    src=$base/analysis/ngc1672_outer_gas_$id
    (cd "$src";grep -Fxq NGC1672_OUTER_GAS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    grep -Fxq 4bfe6dd11ff6c32ff49c491c38548b9f826fc9c0 "$src/revision.txt"
    mkdir "$g"
    cp "$src"/{forces_*.csv,revision.txt,inputs.sha256,artifacts.sha256,job.sbatch,old.csv,COMPLETE} "$g/"
    (cd "$g";sha256sum --strict --status -c artifacts.sha256)
    grep -E '^(directional audit|grid )' "$base/logs/ngc1672_outer_gas_$id.out" > "$g/directions.txt"
    test "$(grep -c '^directional audit' "$g/directions.txt")" = 50
    echo "$src" >> sources.txt
done
sha256sum *_geometry/* > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB check.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt check.py inputs.sha256 sources.txt summary.json *_geometry/* > artifacts.sha256
echo NGC1672_GRID_VERIFIED > COMPLETE
