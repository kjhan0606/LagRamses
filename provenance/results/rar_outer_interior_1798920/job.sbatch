#!/bin/bash
#SBATCH --job-name=rar-out-inner
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_outer_interior_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_outer_interior_%j.err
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
cmp "$0" <(show tools/rar_outer_interior.sbatch)
out=$base/rar_outer_interior_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Static QUMOND and external NFW speed profiles with NGC 5105 mass and distance variations from imaging only. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_outer_interior.py >task.py
root=/home/kjhan/BackUP/rar/data
inp=provenance/results/mhongoose_dr3_screen_inputs
git -C "$repo" archive "$rev" provenance/tools "$inp" |tar xf -
sed '/^data = Path/,$d' provenance/tools/rar_outer_mass.py >provenance/tools/masskernel.py
show results/wallaby_dr2_mom0_inputs/files.csv >wa_files.csv
show results/rar_wallaby_dr2_screen_1765059/screen.csv >screen.csv
for t in overview pairs;do show results/rar_outer_images_1798718/$t.csv >$t.csv;done
show outer_walls_sources_2026-12-21.sha256 >source.sha256
(cd "$root";sha256sum --strict --status -c "$out/source.sha256")
show results/rar_outer_walls_1798776/scans.csv >prior.csv
for t in profiles stellar;do show results/rar_outer_walls_1798776/$t.csv >$t.csv;done
show tools/rar_fire_nativefield.py >native.py
show tools/analyze_qumond_spherical_reference.py >reference.py
show tools/ngc2403_fr02_periodic_boxes.py >stencil.py
show outer_speed_plan_2026-12-21.md >plan.md
show results/rar_outer_nuisance_1798908/sensitivity.csv >sensitivity.csv
export PYTHONPATH="$out" MPLCONFIGDIR="$out/.mpl"
sha256sum plan.md *.py *.txt job.sbatch *.csv source.sha256 provenance/tools/*.py >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB provenance/tools/rar_outer_interior.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq WALL_INTERIOR_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 source.sha256 progress.txt interior.csv interior.png interior.pdf >artifacts.sha256
echo WALL_INTERIOR_VERIFIED >COMPLETE
