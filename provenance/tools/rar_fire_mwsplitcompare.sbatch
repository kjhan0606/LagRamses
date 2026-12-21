#!/bin/bash
#SBATCH --job-name=rar-mwsplitcompare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwsplitcompare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mwsplitcompare_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_fire_mwsplitcompare.sbatch)
out=$base/rar_fire_mwsplitcompare_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Small force and kinematic tables. No snapshots or observations. Disk allocation 64 MiB.' >policy.txt
show tools/rar_fire_mwsplitcompare.py >task.py
show fire_mwtest_split_plan_2026-12-21.md >plan.md
export MPLCONFIGDIR="$out/.mpl" MPLBACKEND=Agg
d="$base/rar_fire_mwshape_1800130"
grep -Fxq MW_SHAPE_VERIFIED "$d/COMPLETE"
grep -Fxq 03b3fea240e568507fc6a74fe3d9b8ed72d46015 "$d/revision.txt"
(cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$d/reference.csv" .
for j in 0 1 2; do
    d="$base/rar_fire_mwsplit_1800123_$j"
    grep -Fxq MW_SPLIT_VERIFIED "$d/COMPLETE"
    grep -Fxq 8372dce573bbd2b602d8c3bbe31a9a6e483c8aa8 "$d/revision.txt"
    cmp "$d/task.py" <(show tools/rar_fire_mwsplit.py)
    cmp "$d/original.csv" <(show results/rar_fire_mwfield_1799867_$j/rings.csv)
    (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cmp "$d/reference_rings.csv" <(show results/rar_fire_mwsky_1800050_$j/recovered.csv)
    cmp "$d/ranges.tsv" <(show results/rar_fire_mwsky_1800050_$j/ranges.tsv)
    cp "$d/reference_rings.csv" recovered$j.csv
    cp "$d/terms.csv" terms$j.csv
    cp "$d/increments.csv" increments$j.csv
done
sha256sum *.py *.csv *.txt plan.md job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq MW_SPLIT_COMPARISON_VERIFIED progress.txt
sha256sum job.sbatch policy.txt revision.txt progress.txt inputs.sha256 budget.csv changes.csv individual.csv budget.pdf budget.png >artifacts.sha256
echo MW_SPLIT_COMPARISON_VERIFIED >COMPLETE
