#!/bin/bash
#SBATCH --job-name=rar-fr02-inner
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_fr02_inner_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_fr02_inner_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND/analysis
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_fr02_inner.sbatch")
mkdir "$base/peak_fr02_inner_$SLURM_JOB_ID"
cd "$base/peak_fr02_inner_$SLURM_JOB_ID"
trap 'touch FAILED' ERR
module purge
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_fr02_inner.py" > inner.py
git -C "$repo" show "$rev:provenance/results/ngc2403_ml_newton_1284238/comparison.csv" > observed.csv
cp "$base/peak_fr02_amr_1789408"/{source.txt,uniform.csv} .
for j in 1789408 1789409 1789416 1789417 1789442 1789443; do
    src=$base/peak_fr02_amr_$j
    (cd "$src"; grep -Fxq FR02_AMR_MEASURED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    case $j in 1789408|1789416|1789442) ml=0.5;; *) ml=0.7;; esac
    cmp "$src/curves.py" <(git -C "$repo" show "$rev:provenance/tools/peak_fr02_amr.py")
    cmp "$src/source.txt" "$base/peak_fr02_amr_1789408/source.txt"
    cmp uniform.csv "$src/uniform.csv"
    mkdir -p "$ml"
    for dir in "$src"/L*; do
        target="$ml/${dir##*/}"
        mkdir "$target"
        cp "$dir"/{solve.log,measurement.json,plane.sha256} "$target/"
        (cd "$dir"; sha256sum --strict --status -c plane.sha256)
        ln -s "$dir/plane.txt" "$target/"
        echo "$j" > "$target/job_id.txt"
    done
done
sha256sum job.sbatch revision.txt inner.py observed.csv source.txt uniform.csv 0.*/*/{measurement.json,plane.sha256,job_id.txt} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR=$PWD/mpl
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB inner.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 inner.{json,csv,pdf,png} > artifacts.sha256
echo FR02_INNER_MEASURED > COMPLETE
