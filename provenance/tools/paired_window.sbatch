#!/bin/bash
#SBATCH --job-name=rar-fft-window
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:06:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_window_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_window_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_window.sbatch")
fore=$base/analysis/paired_forecast_1761110
ref=$base/analysis/paired_fft128_compare_1760898
fine=/gpfs/kjhan/RAR_QUMOND/runs/paired_fft128_1760865_9af5bb17
medium=$base/runs/paired_fft_1760792_b5f44214
test "$(cat "$fine/reference.txt")" = "$medium"
(cd "$fine";echo "e0bc6d6770c0b34d7526467c63ae909a11a0ed19f573cd164f80c43fe50ba5f6  stage.sha256"|sha256sum -c --status)
(cd "$fore"
test "$(cat revision.txt)" = 4128c25172524028a655c32cc93bf43e999ec9dc
echo '0d6bd50c65cb8e1ce5b4a8abd0d223578a8396bacf866bad6be6f1d67a7fe030  artifacts.sha256' |sha256sum -c --status
grep -Fxq RAR_FORECAST_VERIFIED COMPLETE
sha256sum --status -c artifacts.sha256 inputs.sha256)
(cd "$ref";grep -Fxq THREE_MESH_COMPARISON_VERIFIED COMPLETE;sha256sum --status -c artifacts.sha256 inputs.sha256 parents.sha256)
for d in "$medium" "$fine";do
 (cd "$d"
 sha256sum --status -c stage.sha256 parents.sha256
 for k in newtonian qumond;do
   grep -Fxq FFT_RUN_VERIFIED "$k/COMPLETE"
   sha256sum --status -c "$k"/{artifacts,raw,inputs}.sha256
 done)
done
out=$base/analysis/paired_window_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/paired_window.py" > paired_window.py
cp "$fore"/{*.py,extended_64.npz,forecast.npz} .
cp "$ref/bands.csv" .
sha256sum "$fore"/{inputs,artifacts}.sha256 "$ref"/{inputs,artifacts,parents}.sha256 \
    {"$medium","$fine"}/{newtonian,qumond}/density.npz > parents.sha256
sha256sum *.py *.npz bands.csv parents.sha256 > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -IB -c 'import sys,numpy,scipy;print(sys.version,numpy.__version__,scipy.__version__)' > versions.txt
/home/kjhan/miniconda3/bin/python -Bs paired_window.py "$medium" "$fine" |tee report.txt
sha256sum --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 revision.txt job.sbatch versions.txt report.txt response.csv shells.csv > artifacts.sha256
echo RAR_PAIRED_WINDOW_VERIFIED > COMPLETE
