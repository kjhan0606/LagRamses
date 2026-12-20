#!/bin/bash
#SBATCH --job-name=rar-fire-edge
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_edge_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_edge_%j.err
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
cmp "$0" <(show tools/rar_fire_edge.sbatch)
out=$base/rar_fire_edge_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 z=0 post-processing. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_edge.py >task.py
show tools/rar_fire_apertureplot.py >plot.py
export MPLCONFIGDIR=$out/mpl
src=$base/rar_fire_response_1797108
for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/rar_fire_response_1797108/$h.sha256);done
(cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq FIRE_RESPONSE_VERIFIED "$src/COMPLETE"
ln -s "$src"/response.npz .
show results/rar_fire_response_1797108/index.csv >index.csv
show results/rar_fire_pairs_1797124/differences.csv >differences.csv
show results/rar_fire_matched_1797114/rings.csv >rings.csv
for id in 1797157 1797158 1797159;do
    name=$(show results/rar_fire_outer_$id/case.txt)
    [[ $name =~ ^(inner|halo|refine)$ ]]
    show results/rar_fire_outer_$id/forces.csv >"$name.csv"
done
sha256sum *.py *.csv *.npz revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
/home/kjhan/miniconda3/bin/python -IsB plot.py >>progress.txt
grep -Fxq FIRE_EDGE_PLOT_VERIFIED progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_EDGE_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt intrinsic.csv projected.csv summary.csv changes.csv plot.py aperture.png aperture.pdf >artifacts.sha256
echo FIRE_EDGE_VERIFIED >COMPLETE
