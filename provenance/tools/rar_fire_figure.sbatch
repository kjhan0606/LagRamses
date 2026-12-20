#!/bin/bash
#SBATCH --job-name=rar-fire-figure
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_figure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_figure_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_fire_figure.sbatch)
out=$base/rar_fire_figure_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
echo "FIRE-2 Core figure. Public data only. No target velocities, no new snapshots or backups. 1 GiB disk allowance." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt

show tools/rar_fire_figure.py >task.py
py=/home/kjhan/miniconda3/bin/python
for f in rings joint native;do
    show "results/rar_fire_transfer_1795267/$f.csv" >"first_$f.csv"
    show "results/rar_fire_suite_1795288/$f.csv" >"$f.csv"
    show "results/rar_fire_suite_1795288/artifacts.sha256"|grep -F "  $f.csv" >>source.sha256
done
sha256sum --strict --status -c source.sha256
sha256sum source.sha256 task.py *.csv >inputs.sha256
export MPLCONFIGDIR=$out/mpl
env -u LD_LIBRARY_PATH "$py" -IsB task.py
cmp j124433.csv <(show results/rar_fire_suite_1795288/j124433.csv)
sha256sum --strict --status -c inputs.sha256
sha256sum task.py policy.txt revision.txt job.sbatch inputs.sha256 source.sha256 j124433.csv j124433.pdf j124433.png >artifacts.sha256
echo FIRE_HALO_FIGURE >COMPLETE
