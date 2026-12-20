#!/bin/bash
#SBATCH --job-name=rar-angst-report
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/angst_phase_report_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/angst_phase_report_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/angst_phase_report.sbatch)
out=$base/analysis/angst_phase_report_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
echo 'Existing force tables only. No measured rotation, no snapshots or backups. 512 MiB allowance.' >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/angst_phase_report.py >task.py
mkdir phase geometry
for f in revision.txt job.sbatch inputs.sha256 policy.txt summary.json rings.csv curvature.csv artifacts.sha256 COMPLETE;do
    show results/angst_phase_1798344/$f >phase/$f
done
for f in revision.txt job.sbatch inputs.sha256 policy.txt summary.json results.csv artifacts.sha256 COMPLETE;do
    show results/angst_phase_geometry_1798365/$f >geometry/$f
done
show results/angst_phase_1798344/progress.txt.gz | gzip -dc >phase/progress.txt
(cd phase;grep -Fxq ANGST_PHASE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
(cd geometry;grep -Fxq ANGST_PHASE_GEOMETRY_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
export MPLCONFIGDIR="$out/mpl"
sha256sum revision.txt job.sbatch policy.txt task.py phase/* geometry/* >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 policy.txt summary.json phase.png phase.pdf task.py >artifacts.sha256
echo ANGST_PHASE_REPORT_VERIFIED >COMPLETE
