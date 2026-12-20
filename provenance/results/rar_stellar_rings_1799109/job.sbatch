#!/bin/bash
#SBATCH --job-name=rar-star-rings
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_stellar_rings_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_stellar_rings_%j.err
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
cmp "$0" <(show tools/rar_stellar_rings.sbatch)
out=$base/rar_stellar_rings_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'SkyMapper and IRAC stellar shapes in fixed annuli. No velocities, spectra, simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_stellar_rings.py >task.py
show stellar_rings_plan_2026-12-21.md >plan.md
show results/rar_p2_hi43_1789516/audit.csv >audit.csv
show results/rar_p2_dr2h_optical_1769304/merged_audit.csv >centres.csv
show results/rar_p2_gz_geometry_1789561/optical.csv >optical.csv
show results/rar_p2_gz17_1789531/images.json >images.json
show results/rar_p2_s4g5088_1789637/summary.json >s4g.json
show results/rar_p2_s4g5088_1789637/inputs.sha256 |grep -E '  NGC5088.*fits$' >ir.sha256
ln -s "$base/rar_p2_gz17_1789531/images" images
for f in NGC5088.1.final_mask.fits NGC5088.phot.1.fits;do ln -s "$base/rar_p2_s4g5088_1789637/$f" .;done
test "$(wc -l < ir.sha256)" = 2
sha256sum --strict --status -c ir.sha256
export MPLCONFIGDIR="$out/.mpl"
sha256sum task.py job.sbatch *.txt *.csv *.json plan.md ir.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256 ir.sha256 pixels.sha256
grep -Fxq STELLAR_RINGS_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt plan.md ir.sha256 pixels.sha256 details.csv summary.csv candidates.csv recovery.csv shapes.png >artifacts.sha256
echo STELLAR_RINGS_VERIFIED >COMPLETE
