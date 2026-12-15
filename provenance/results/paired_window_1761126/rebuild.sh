#!/bin/bash
# Recompute the early acceleration prediction, comparisons and figure from saved density endpoints.
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH LD_LIBRARY_PATH PYTHONOPTIMIZE
src=$(cd "$(dirname "$0")" && pwd)
medium="$src/../paired_fft_1760827"
archive="$src/../paired_shell_1760240/replay"
out=${1:?new output directory}
py=${PYTHON:-python3}
(cd "$src"; sha256sum --status -c archive.sha256)
mkdir "$out"
cd "$out"
export MPLCONFIGDIR=$PWD/mpl
cp "$src"/compare/paired_fft128_compare.py "$src"/forecast/*.py "$src/window/paired_window.py" "$src/plot/paired_window_plot.py" .
cp "$archive/extended_64.npz" .
sha256sum --status -c "$src/forecast/inputs.sha256"
"$py" -Bs paired_fft128_compare.py "$archive" "$medium" "$src" > summary.json
for f in bands.csv summary.json;do cmp "$f" "$src/compare/$f";done
"$py" -Bs paired_forecast.py > forecast.txt
cmp forecast.csv "$src/forecast/forecast.csv"
"$py" -Bs paired_window.py "$medium" "$src" > response.txt
for f in response.csv shells.csv;do cmp "$f" "$src/window/$f";done
"$py" -Bs paired_window_plot.py > plot.txt
cmp gas_window.pdf "$src/plot/gas_window.pdf"
echo "Matched three grids, the two Fourier predictions, band and shell results, and the figure."
