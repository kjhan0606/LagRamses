#!/bin/bash
#SBATCH --job-name=rar-force-choice
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_choice_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_choice_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_force_choice.sbatch)
out=/gpfs/kjhan/RAR_QUMOND/analysis/peak_force_choice_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_force_regions_plan_2026-12-21.md >plan.md
echo 'Analysis of force and velocity tables only. No snapshots or backups. 128 MiB allowance.' >policy.txt
show tools/peak_force_choice.py >task.py
stage(){
    local src=results/peak_force_$1
    local file=$2 target=$3
    show "$src/$file" >"$target"
    show "$src/artifacts.sha256" |awk -v n="$file" -v t="$target" '$2==n {print $1"  "t}'|sha256sum --strict --status -c -
}
for f in ordering.csv rates.csv blocks.csv;do stage regions_1800730 "$f" "$f";done
stage grid_1799446 matches.npz matches.npz
stage flow_1799455 flow.npz flow.npz
stage flow_1799455 summary.json flows.json
sha256sum revision.txt job.sbatch task.py plan.md policy.txt *.csv *.npz flows.json >inputs.sha256
export MPLCONFIGDIR=$PWD/mpl
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 policy.txt plan.md summary.json regions.pdf regions.png >artifacts.sha256
cmp summary.json <(show results/peak_force_choice_1800731/summary.json)
echo FORCE_CHOICE_VERIFIED >COMPLETE
