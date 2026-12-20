#!/bin/bash
#SBATCH --job-name=rar-ic1954-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_bias_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_bias_plot_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ic1954_bias_plot.sbatch)
out=$base/ic1954_bias_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
export MPLCONFIGDIR="$out/mpl"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail . | tail -1)" -gt 1073741824
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Archived classification counts only. No measured velocity, new dump or backup." >policy.txt
for code in ic1954_beam disc_linear_response ic1954_joint ic1954_sky ic1954_mock ic1954_class ic1954_factor ic1954_robust ic1954_flow ic1954_bias ic1954_bias_plot;do
    show "tools/$code.py" > "$code.py"
done
src=results/ic1954_bias_1794203
show "$src/artifacts.sha256" >parent.sha256
for p in errors.json report.txt revision.txt COMPLETE; do show "$src/$p" >"parent_$p"; done
grep -Fxq IC1954_BIAS_MEASURED parent_COMPLETE
grep -Fxq b6b93dc7645a0295420d1cfa4027cfc8718f1916 parent_revision.txt
grep -E '  (errors.json|report.txt|revision.txt)$' parent.sha256 | sed 's/  /  parent_/' >subset.sha256
test "$(wc -l <subset.sha256)" = 3
sha256sum --strict --status -c subset.sha256
ln -s parent_errors.json errors.json
sha256sum *.py parent* job.sbatch revision.txt policy.txt subset.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB ic1954_bias_plot.py >report.txt
cmp report.txt parent_report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 report.txt summary.json bias.pdf preview.png >artifacts.sha256
echo IC1954_BIAS_PLOT_VERIFIED > COMPLETE
