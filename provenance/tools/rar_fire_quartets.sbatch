#!/bin/bash
#SBATCH --job-name=rar-fire-quads
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_quartets_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_quartets_%j.err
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
cmp "$0" <(show tools/rar_fire_quartets.sbatch)
out=$base/rar_fire_quartets_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Baryonic SPARC columns and existing simulated fields only. No observed speed or error columns. No new dumps or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_quartets.py >task.py
show results/sparc_cross_pairs_1755516/parents.sha256 >parents.sha256
sha256sum --strict --status -c parents.sha256
show results/rar_p2_sparcout_1797347/hosts.csv >hosts.csv
show results/rar_p2_sparcnear_1797363/solutions.csv >solutions.csv
for x in m11b:rar_p2_fireqfield_1797200 m11q:rar_p2_fireqfield_1797205 m11c:rar_fire_mhdfield_1797369_1 m11v:rar_fire_mhdfield_1797369_2;do
    for t in fields choices;do
        show "results/${x#*:}/$t.csv" >"${x%:*}_$t.csv"
        cmp "${x%:*}_$t.csv" "$base/${x#*:}/$t.csv"
    done
done
sha256sum *.py *.csv parents.sha256 revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py /home/kjhan/BackUP/rar >progress.txt
sha256sum --strict --status -c parents.sha256 inputs.sha256
grep -Fxq SPARC_QUARTETS_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt counts.csv targets.csv fire.csv quartets.csv >artifacts.sha256
echo SPARC_QUARTETS_VERIFIED >COMPLETE
