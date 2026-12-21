#!/bin/bash
#SBATCH --job-name=rar-trace-precision
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_trace_precision_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_trace_precision_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
level=$2
case $level in
 9) parent=$base/zoom_ic_precision_1802438; marker=TWO_PRECISION_ZOOM_FIELDS_MEASURED ;;
 12) parent=$base/g451_ic_precision_1802464; marker=G451_PRECISION_COMPARISON_MEASURED ;;
 *) exit 2 ;;
esac
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_trace_precision.sbatch)
(cd "$parent"; grep -Fxq "$marker" COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/g451_trace_precision_${level}_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for script in zoom_trace_precision lcdm_g434_trace_density; do show tools/$script.py >$script.py; done
show results/g451_trace_ic_models_1802002/report.json >models.json
show results/g451_trace_ic_species_1802001/report.json >species.json
seed=/gpfs/kjhan/RAR_QUMOND/initial_conditions/g451_seed_pair_1801685
(cd "$seed"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
if [[ $level == 12 ]];then (cd "$seed"; sha256sum --strict --status -c fields.sha256);fi
(cd "$parent"; sha256sum --strict --status -c fields.sha256)
sha256sum "$parent"/{artifacts,fields}.sha256 "$seed"/{regions.json,points.txt} *.py models.json species.json >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u PYTHONPATH -u PYTHONOPTIMIZE -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB zoom_trace_precision.py "$parent" "$level"
sha256sum --strict --status -c inputs.sha256
sha256sum trace.json inputs.sha256 job.sbatch revision.txt >artifacts.sha256
echo "G451_TRACE_PRECISION_MEASURED $level" >COMPLETE
