#!/bin/bash
#SBATCH --job-name=rar-ddo-equal-fig
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_equal_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_equal_plot_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo154_equal_plot.sbatch)
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo154_equal_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
echo "Read archived DDO 154 ring fields only. No dumps or backups. 128 MiB budget." >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
for ref in ddo154_equal_1798868 ddo154_order_ml_1798691;do
    show "results/$ref/artifacts.sha256" >"$ref.sha256"
    while read -r hash file;do
        if [[ $file == *.csv ]];then
            show "results/$ref/$file" >"$file"
            echo "$hash  $file"|sha256sum --strict --status -c -
        fi
    done <"$ref.sha256"
done
show tools/ddo154_equal_plot.py >task.py
sha256sum revision.txt job.sbatch policy.txt task.py *.csv ddo*.sha256 >inputs.sha256
export MPLCONFIGDIR="$out/mpl"
/home/kjhan/miniconda3/bin/python -IsB task.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch policy.txt inputs.sha256 equal.pdf equal.png summary.json comparisons.csv >artifacts.sha256
echo DDO154_EQUAL_PLOT_VERIFIED >COMPLETE
