#!/bin/bash
#SBATCH --job-name=rar-ir5088
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_ir5088_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_ir5088_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_ir5088.sbatch)
out=$base/rar_ir5088_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'NGC 5088 static force and projection from IRAC, integrated H I and detection channel counts. No observed velocities, spectra, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_ir5088.py >task.py
show ir5088_plan_2026-12-21.md >plan.md
d=$base/rar_p2_s4g_force_1790220
cmp "$d/artifacts.sha256" <(show results/rar_p2_s4g_force_1790220/artifacts.sha256)
(cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$d"/{*.py,*.dat,hmf.csv,s4g.csv,merged_audit.csv,merged_manifest.csv,manifest.csv,source_metadata.csv,summary.json} .
cp "$d/fields.csv" oldfields.csv
cp "$d/local.csv" oldlocal.csv
ln -s "$base/rar_p2_dr2h_chancount_1773200/channel_count" .
show results/rar_stellar_rings_1799109/summary.csv >shapes.csv
show results/rar_stellar_rings_1799109/ir.sha256 >ir.sha256
for f in NGC5088.1.final_mask.fits NGC5088.phot.1.fits;do ln -s "$base/rar_p2_s4g5088_1789637/$f" .;done
sha256sum --strict --status -c ir.sha256
export MPLCONFIGDIR="$out/.mpl"
sha256sum *.py job.sbatch *.txt *.csv *.dat *.json plan.md ir.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256 ir.sha256
grep -Fxq IR5088_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt plan.md photometry.csv geometry.csv gravity.csv contrasts.csv ring3.csv >artifacts.sha256
echo IR5088_VERIFIED >COMPLETE
