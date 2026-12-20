#!/bin/bash
#SBATCH --job-name=rar-fire-law
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_law_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_law_%j.err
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
cmp "$0" <(show tools/rar_fire_law.sbatch)
out=$base/rar_fire_law_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Baryonic SPARC columns and existing simulated fields only. No observed speed or error columns. No new dumps or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_law.py >task.py
d=rar_fire_quartets_1797689
cmp "$base/$d/artifacts.sha256" <(show results/$d/artifacts.sha256)
(cd "$base/$d";grep -Fxq SPARC_QUARTETS_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$base/$d"/{fire.csv,quartets.csv,hosts.csv,m11b_fields.csv,parents.sha256} .
for f in LVHIS007.head.cards NGC1003.head.cards cards.sha256;do show "results/sparc_four_beams/$f" >"$f";done
sha256sum --strict --status -c parents.sha256 cards.sha256
sha256sum *.py *.csv parents.sha256 cards.sha256 *.cards revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py /home/kjhan/BackUP/rar >progress.txt
sha256sum --strict --status -c parents.sha256 inputs.sha256
grep -Fxq SPARC_LAW_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt law.csv precision.csv limits.csv best.csv beams.csv >artifacts.sha256
echo SPARC_LAW_VERIFIED >COMPLETE
