#!/bin/bash
#SBATCH --job-name=rar-halo-core
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_halo_core_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_halo_core_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_halo_core.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
out=$base/analysis/rar_halo_core_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Existing ring tables only. No simulations, snapshots, backups, or new velocities." > policy.txt
for f in rings.json distances.json;do git -C "$repo" show "$rev:provenance/results/rar_ring_projection_1759026/$f" > "$f";done
src=$root/data/sparc/SPARC_Lelli2016c.mrt
echo "5aa0501f6b0d881fa579030e315e7b5b6ef561a5bd3a07472f9929c7e5728243  $src" |sha256sum -c --status
awk '$1=="NGC7793" || $1=="DDO154" {print $1, $3, $10}' "$src" > photometry.txt
git -C "$repo" show "$rev:provenance/tools/rar_halo_core.py" > rar_halo_core.py
sha256sum revision.txt job.sbatch policy.txt photometry.txt rings.json distances.json rar_halo_core.py > inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -Bs rar_halo_core.py > summary.txt
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 summary.txt cases.csv bounds.csv > artifacts.sha256
echo CORE_CHECKED > COMPLETE
