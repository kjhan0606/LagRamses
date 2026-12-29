#!/bin/bash
#SBATCH --job-name=rar-iv-figproj
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_projection_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_projection_plot_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/iv_projection_plot.sbatch")
show(){ git -C "$repo" show "$rev:provenance/$1"; }
out=$base/analysis/iv_projection_plot_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Read projected velocities from 1895452 and 1895474. No simulation, snapshots or backups." >policy.txt
for pair in project:1895452 gasview:1895474;do
    stem=iv_${pair%:*}
    src=$base/analysis/${stem}_${pair#*:}
    grep -Fxq "${stem^^}_VERIFIED" "$src/COMPLETE"
    cmp "$src/job.sbatch" <(show tools/"$stem".sbatch)
    cmp "$src/$stem.py" <(show tools/"$stem".py)
    (cd "$src";test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
    sha256sum "$src/artifacts.sha256" >>parents.sha256
done
cp "$base/analysis/iv_project_1895452/views.csv" project.csv
cp "$base/analysis/iv_project_1895452/result.json" .
cp "$base/analysis/iv_gasview_1895474/views.csv" gas.csv
cp "$base/analysis/iv_gasview_1895474/summary.csv" .
show tools/iv_projection_plot.py >iv_projection_plot.py
sha256sum job.sbatch *.txt *.py *.csv result.json parents.sha256 >inputs.sha256
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR="$out/mpl"
/home/kjhan/miniconda3/bin/python -sB iv_projection_plot.py
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch policy.txt revision.txt parents.sha256 inputs.sha256 quality.csv {viewing,sightline}.{pdf,png} >artifacts.sha256
echo IV_PROJECTION_PLOT_VERIFIED >COMPLETE
