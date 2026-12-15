#!/bin/bash
# Rebuild from compact inputs in an unused output directory supplied as argument.
set -Eeuo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
py=${PYTHON:-python3}
src=$(cd "$(dirname "$0")" && pwd)
out=${1:?provide a fresh output directory}
(cd "$src";sha256sum -c --status SHA256SUMS)
mkdir "$out"
cd "$out"
export MPLCONFIGDIR=$PWD/mpl
t="$src/provenance/tools"
r="$src/provenance/results"
cp "$r/rar_ring_projection_1759026/rings.json" .
"$py" -Bs "$t/rar_ring_projection.py"
cmp distances.json "$r/rar_ring_projection_1759026/distances.json"
cmp summary.json "$r/rar_ring_projection_1759026/summary.json"
(cd "$t";"$py" -Bs -m unittest -v test_rar_marginal)
"$py" -Bs "$t/rar_marginal.py"
"$py" -Bs "$t/ddo52_shape.py"
for f in report.json ddo52.csv pairs.csv polygon.json;do cmp "$f" "$src/reference/$f";done
"$py" -Bs "$t/plot_ddo154_pressure.py" ddo154_pressure
cp "$src/core/photometry.txt" .
"$py" -Bs "$t/rar_halo_core.py"
"$py" -Bs "$t/rar_core_time.py"
"$py" -Bs "$t/rar_core_plot.py"
for f in cases.csv bounds.csv durations.csv intervals.csv sensitivity.csv plotted.csv;do cmp "$f" "$src/core/$f";done
mkdir mass
(cd mass;cp -r "$src/mass"/{ml_0,ml_1,table2_0,table2_1} .
 "$py" -Bs "$t/ddo52_mass_audit.py"
 for f in predictions.csv summary.csv results.json;do cmp "$f" "$src/mass/$f";done)
"$py" -Bs "$src/check_tables.py"
for f in pilot_rar.pdf core_separation.pdf ddo52_shape.pdf ddo154_pressure.pdf;do cmp "$f" "$src/reference/$f";done
sha256sum *.pdf tables.json
echo "Paper I. Four figures and eight tables verified."
