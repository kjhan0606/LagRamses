#!/bin/bash
#SBATCH --job-name=rar-p1-plummer
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_plummer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_plummer_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass full source commit}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/rar_p1_plummer_reference.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -ge 268435456
root=$base/analysis/rar_p1_plummer_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf '%s\n' "$revision" > revision.txt
printf '%s\n' 'Fixed Plummer source, periodic QUMOND stencil compared with analytic isolated spherical field.' \
    'Three uniform grids, zero simulation snapshots or backups, CSV/JSON and logs only.' \
    "free_bytes=$free" > output_policy.txt
git -C "$repo" archive "$revision" provenance/tools/rar_p1_plummer_reference.py \
    provenance/tools/analyze_qumond_spherical_reference.py | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/rar_p1_plummer_reference.py products > analysis.log
sha256sum revision.txt output_policy.txt analysis.log products/{rings.csv,summary.json} \
    provenance/tools/{rar_p1_plummer_reference,analyze_qumond_spherical_reference}.py > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf '%s\n' RAR_P1_PLUMMER_REFERENCE_COMPLETE > COMPLETE
