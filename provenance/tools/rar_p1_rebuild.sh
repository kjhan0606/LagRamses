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
# Replay the correlation bounds from the profiles just regenerated.
mkdir -p covariance/provenance/{tools,results/{ddo52_mass_audit_1759626,rar_marginal_1759449,ddo52_hi_refit_1746289/products}}
cp mass/predictions.csv covariance/provenance/results/ddo52_mass_audit_1759626/
cp ddo52.csv covariance/provenance/results/rar_marginal_1759449/
cp "$r/ddo52_hi_refit_1746289/products/comparison.csv" covariance/provenance/results/ddo52_hi_refit_1746289/products/
cp "$t/"rar_p1_{corr,covcheck}.py covariance/provenance/tools/
(cd covariance
 "$py" -Bs provenance/tools/rar_p1_corr.py
 "$py" -Bs provenance/tools/rar_p1_covcheck.py
 for f in bounds.csv summary.json verification.txt;do cmp "$f" "$src/correlation/$f";done)
echo "Paper I. Recovered all correlation bounds and the unequal-correlation example."
mkdir halo
cp -r "$src/halo/provenance" halo/
(cd halo
 "$py" -Bs provenance/tools/rar_convex_pair.py > summary.txt
 for f in bounds.json common.json;do cmp "$f" "$src/halo/$f";done)
echo "Paper I. Recovered both NGC 2403 grid fits."
sha256sum covariance/{bounds.csv,summary.json,verification.txt} halo/{bounds.json,common.json}
# Recompute the NGC 7793 fields from the two surface density profiles.
mkdir stellar
(cd stellar
 while read -r hash name; do
     [[ "$name" =~ ^[a-zA-Z0-9_.-]+$ ]]
     cp "$src/stellar/$name" .
 done < "$src/stellar/inputs.sha256"
 sha256sum --status -c "$src/stellar/inputs.sha256"
 "$py" -Bs rar_p1_stellar.py > analysis.log
 sha256sum --status -c "$src/stellar/inputs.sha256"
 for f in calibration.json profiles.json sensitivity.csv summary.json; do
    cmp "$f" "$src/stellar/$f"
 done)
echo "Paper I. Recovered the NGC 7793 fields and halo assignments on four grids."
