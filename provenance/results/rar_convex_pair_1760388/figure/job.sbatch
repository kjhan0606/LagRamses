#!/bin/bash
#SBATCH --job-name=rar-halo-fig
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_halo_fig_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_halo_fig_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_halo_fig.sbatch")
out=$base/analysis/rar_halo_fig_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
src=$base/analysis/rar_convex_pair_1760388
(cd "$src"; grep -Fxq RAR_CONVEX_PAIR_CHECKED COMPLETE
 grep -Fxq b5f487a9ca69146debb043a63c45668bd73cfbcd revision.txt
 sha256sum --status -c artifacts.sha256
 sha256sum --status -c inputs.sha256)
cp "$src"/{bounds,common}.json .
git -C "$repo" show "$rev:provenance/tools/rar_halo_fig.py" > rar_halo_fig.py
sha256sum bounds.json common.json rar_halo_fig.py > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -Bs rar_halo_fig.py | tee summary.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.txt halo_degeneracy.{png,pdf} kuzmin.csv paired_speeds.csv > artifacts.sha256
echo RAR_HALO_FIG_CHECKED > COMPLETE
