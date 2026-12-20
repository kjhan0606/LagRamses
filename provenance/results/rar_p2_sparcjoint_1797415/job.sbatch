#!/bin/bash
#SBATCH --job-name=rar-p2-sparcjoint
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_sparcjoint_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_sparcjoint_%j.err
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
cmp "$0" <(show tools/rar_p2_sparcjoint.sbatch)
out=$base/rar_p2_sparcjoint_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'SPARC baryonic mass components only. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
show results/sparc_cross_pairs_1755516/parents.sha256 >parents.sha256
sha256sum --strict --status -c parents.sha256
show results/rar_p2_sparcout_1797347/hosts.csv >hosts.csv
show results/rar_p2_fireenv_1797313/profiles.csv >profiles.csv
show results/rar_p2_firemassfit_1797224/profiles.csv >mass.csv
show results/rar_p2_fireneutral_1797248/profiles.csv >neutral.csv
show results/rar_p2_sparcnear_1797363/solutions.csv >solutions.csv
show tools/rar_p2_sparcjoint.py >task.py
sha256sum *.py *.csv parents.sha256 revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py /home/kjhan/BackUP/rar >progress.txt
sha256sum --strict --status -c parents.sha256
sha256sum --strict --status -c inputs.sha256
grep -Fxq SPARC_JOINT_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt parents.sha256 counts.csv targets.csv allowed.csv fits.csv >artifacts.sha256
echo SPARC_JOINT_VERIFIED >COMPLETE
