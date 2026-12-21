#!/bin/bash
#SBATCH --job-name=rar-trace-mask-size
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_trace_mask_capacity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_trace_mask_capacity_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_trace_mask_capacity.sbatch)
out=$base/analysis/zoom_trace_mask_capacity_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch; echo "$rev" >revision.txt
ln -s "$base/initial_conditions/g451_seed_pair_1801685" g451_seed
cp "$base/initial_conditions/g451_reader_inputs_1801722/capacity.json" control.json
show results/zoom_first_mass_1801836/l.json >first.json
show results/zoom_target_grids_1802267/summary.json >regions.json
for script in zoom_trace_mask_capacity lcdm_g434_trace_density peak_r2_capacity; do show tools/$script.py >$script.py; done
for t in g487 g503; do
 if [[ $t == g487 ]]; then id=1802568; else id=1802569; fi
 src=$base/analysis/${t}_seed_inputs_$id
 (cd "$src"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
 cp "$src/points.txt" "$t.txt"
done
show results/ddo47_trace_1756700/products/points_g1059.txt >g1059.txt
for t in g1059 g487 g503; do show results/zoom_target_grids_1802267/${t}_l.conf >$t.conf; done
sha256sum g451_seed/l.json g451_seed/l/ics/level_011/ic_refmap *.py *.conf *.json *.txt >inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u PYTHONPATH -u PYTHONOPTIMIZE -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB zoom_trace_mask_capacity.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 capacity.json >artifacts.sha256
echo ZOOM_TRACE_MASK_CAPACITY_MEASURED >COMPLETE
