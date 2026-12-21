#!/bin/bash
#SBATCH --job-name=rar-inner-spin
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_inner_spin_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_inner_spin_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset PYTHONHOME PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_inner_spin.sbatch)
out=$base/analysis/zoom_inner_spin_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
for s in zoom_inner_spin lcdm_g434_trace_density; do show "tools/$s.py" >"$s.py";done
ref=$base/analysis/zoom_initial_gas_spin_1804517
(cd "$ref"; grep -Fxq INITIAL_GAS_SPIN_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
cmp "$ref/lcdm_g434_trace_density.py" lcdm_g434_trace_density.py
cp "$ref/spin.json" .
cmp spin.json <(show results/zoom_initial_gas_spin_1804517/spin.json)
inner=results/zoom_inner_origins_1804608
for f in membership.csv history.csv; do show "$inner/$f" >"$f"; done
show "$inner/artifacts.sha256" | grep -E '  (membership|history).csv$' | sha256sum --strict --status -c -
for g in g434 g451 g470;do
    src=results/zoom_gas_origins_1803870/$g
    show "$src/origins.csv.gz" >"$g.csv.gz"
    show "$src/summary.json" >"$g.json"
    show "$src/artifacts.sha256" | sed -n -e "s/  origins.csv.gz$/  $g.csv.gz/p" -e "s/  summary.json$/  $g.json/p" |sha256sum --strict --status -c -
    seed=$(/home/kjhan/miniconda3/bin/python -IsB -c 'import json,sys; a,b=[json.load(open(f)) for f in sys.argv[1:]]; assert a["seed"]==b["seed"]; print(a["seed"])' "$g.json" "$ref/$g.json")
    grep 'level_012/' "$ref/$g-fields.sha256" >"$g-fields.sha256"
    test "$(wc -l <"$g-fields.sha256")" = 10
    (cd "$seed";sha256sum --strict --status -c "$out/$g-fields.sha256")
done
sha256sum *.py *.csv.gz membership.csv history.csv *.json *-fields.sha256 "$ref/artifacts.sha256" >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB zoom_inner_spin.py >summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt inner.csv summary.txt >artifacts.sha256
echo INNER_GAS_SPIN_VERIFIED >COMPLETE
