#!/bin/bash
#SBATCH --job-name=rar-early-gas-fig
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_early_gas_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_early_gas_plot_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_early_gas_plot.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/peak_early_gas_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
echo "Read four compact tables only. No snapshots or backups." > policy.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/peak_early_gas_plot.py" > draw.py
for input in 'early peak_mass_history_1790883' 'late peak_mass_history_1790888' 'control peak_gas_impulse_1793606' 'flow peak_gas_impulse_1793614';do
    read -r label name <<< "$input"
    file="$rev:provenance/results/$name"
    git -C "$repo" show "$file/summary.json" > "$label.json"
    git -C "$repo" show "$file/artifacts.sha256" | sed -n "s/  summary.json$/  $label.json/p" >> inputs.sha256
done
test "$(wc -l <inputs.sha256)" = 4
sha256sum revision.txt job.sbatch draw.py policy.txt >>inputs.sha256
sha256sum --strict --status -c inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR=$out/mpl
/home/kjhan/miniconda3/bin/python -IsB draw.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 summary.json gas.pdf gas.png >artifacts.sha256
echo EARLY_GAS_COMPARED >COMPLETE
