#!/bin/bash
#SBATCH --job-name=rar-zoom-waves
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_spin_waves_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_spin_waves_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_spin_waves.sbatch)
out=$base/analysis/zoom_spin_${2:-waves}_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
mode=${2:-waves}
case "$mode" in
  waves|omitted|lattice|pairs) ;;
  *) exit 2 ;;
esac
for code in zoom_spin_"$mode" zoom_inner_spin lcdm_g434_trace_density qumond_parent_spectra lcdm_g434_music_replay;do
    show tools/"$code".py >"$code".py
done
show results/peak_reference_ic_1781020/normalization.json >normalization.json
if [[ $mode == pairs ]];then
    control=results/zoom_spin_lattice_1805300
    show "$control"/lattice.csv >lattice.csv
    show "$control"/artifacts.sha256 | grep "  lattice.csv$" | sha256sum --strict --status -c -
fi
spin=results/zoom_inner_spin_1805225
show "$spin"/inner.csv >inner.csv
show "$spin"/artifacts.sha256 | grep '  inner.csv$' | sha256sum --strict --status -c -
for f in membership.csv history.csv; do show results/zoom_inner_origins_1804608/"$f" >"$f"; done
for pair in g434:1802012 g451:1802002 g470:1802003;do
    g=${pair%:*}
    src=results/zoom_gas_origins_1803870/$g
    show "$src"/origins.csv.gz >"$g.csv.gz"
    show "$src"/summary.json >"$g.json"
    report=results/${g}_trace_ic_models_${pair#*:}
    show "$report"/seed.sha256 >"$g-seed.sha256"
    sha256sum --strict --status -c "$g-seed.sha256"
    seed=$(dirname "$(awk '$2 ~ /\/inputs.sha256$/ {print $2}' "$g-seed.sha256")")
    test "$seed" = "$(/home/kjhan/miniconda3/bin/python -IsB -c 'import json,sys;print(json.load(open(sys.argv[1]))["seed"])' "$g.json")"
    show "$report"/fields.sha256 | grep 'level_012/' >"$g-fields.sha256"
    test "$(wc -l <"$g-fields.sha256")" = 10
    (cd "$seed"
     grep '  noise.sha256$' artifacts.sha256 | sha256sum --strict --status -c -
     grep -E '  [lq]/music.conf$|/transfer_z99.dat$' inputs.sha256 >"$out/$g-model.sha256"
     test "$(wc -l <"$out/$g-model.sha256")" = 4
     sha256sum --strict --status -c "$out/$g-model.sha256" "$out/$g-fields.sha256"
     grep '  wnoise_0008.bin$' noise.sha256 >"$out/$g-noise.sha256"
     (cd l;sha256sum --strict --status -c "$out/$g-noise.sha256")
     sha256sum "$seed"/{l,q}/music.conf_log.txt >>"$out/logs.sha256")
done
show "$spin"/inputs.sha256 | grep -E '  (g[0-9]+(\.json|\.csv.gz|-fields.sha256)|membership.csv|history.csv)$' >baseline.sha256
test "$(wc -l <baseline.sha256)" = 11
sha256sum --strict --status -c baseline.sha256 logs.sha256
sha256sum *.py *.csv.gz *.csv *.json *-*.sha256 baseline.sha256 logs.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB zoom_spin_"$mode".py >summary.txt
sha256sum --strict --status -c inputs.sha256 logs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt "$mode".csv summary.txt >artifacts.sha256
echo "ZOOM_SPIN_${mode^^}_VERIFIED" >COMPLETE
