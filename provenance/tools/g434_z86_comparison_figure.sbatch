#!/bin/bash
#SBATCH --job-name=rar-g434-z86-figure
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_z86_figure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_z86_figure_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_z86_comparison_figure.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -ge 67108864
root=$base/analysis/g434_z86_figure_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Plot existing z85.87 three-arm density and gas-only Jeans proxy summaries.' \
    'No simulation or snapshot; one PDF and small text files.' "free_bytes=$free" > output_policy.txt
git -C "$repo" archive "$rev" provenance/tools/g434_z86_comparison_figure.py \
    provenance/results/g434_z86_three_arm_1766353_1766422_1766267/sites/sites.json \
    provenance/results/g434_z86_three_arm_1766353_1766422_1766267/jeans/jeans.json | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR="$root/mpl"
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/g434_z86_comparison_figure.py \
    provenance/results/g434_z86_three_arm_1766353_1766422_1766267/sites/sites.json \
    provenance/results/g434_z86_three_arm_1766353_1766422_1766267/jeans/jeans.json g434_z86_comparison.pdf
sha256sum revision.txt output_policy.txt provenance/tools/g434_z86_comparison_figure.py \
    provenance/results/g434_z86_three_arm_1766353_1766422_1766267/{sites/sites.json,jeans/jeans.json} \
    g434_z86_comparison.pdf > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf '%s\n' G434_Z86_FIGURE_COMPLETE > COMPLETE
