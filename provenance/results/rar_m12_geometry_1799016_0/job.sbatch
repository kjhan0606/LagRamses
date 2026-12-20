#!/bin/bash
#SBATCH --job-name=rar-m12-geom
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --array=0-1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_m12_geometry_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_m12_geometry_%A_%a.err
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
cmp "$0" <(show tools/rar_m12_geometry.sbatch)
out=$base/rar_m12_geometry_${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Static QUMOND baryon grid with NGC 5105 mass and distance variations from imaging only. No observed velocities, new simulations, snapshots or backups. 1 GiB disk budget.' >policy.txt
show tools/rar_m12_geometry.py >task.py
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
show fire_ngc5105_plan_2026-12-21.md >plan.md
show results/rar_outer_nuisance_1798908/sensitivity.csv >sensitivity.csv
show results/rar_outer_interior_1798920/interior.csv >interior.csv
export PYTHONPATH="$out" MPLCONFIGDIR="$out/.mpl"
d=$base/rar_m12_discs_1798997
grep -Fxq M12_DISC_GRID_VERIFIED "$d/COMPLETE"
grep -Fxq f8df371e374ef66136e16c246342aa5ed59df506 "$d/revision.txt"
(cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$d/discs.npz" previous.npz
cp "$d/grid.csv" previous.csv
show tools/rar_m12_bound.py >bound.py
echo "$SLURM_ARRAY_TASK_ID" >index.txt
sha256sum plan.md previous.npz *.py *.txt job.sbatch *.csv source.sha256 provenance/tools/*.py >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB provenance/tools/rar_m12_geometry.py "$SLURM_ARRAY_TASK_ID" >progress.txt
/home/kjhan/miniconda3/bin/python -IsB bound.py >>progress.txt
grep -Fxq M12_BOUND_VERIFIED progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq M12_GEOMETRY_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 source.sha256 progress.txt index.txt bound.py grid.csv discs.npz limits.csv >artifacts.sha256
echo M12_GEOMETRY_VERIFIED >COMPLETE
