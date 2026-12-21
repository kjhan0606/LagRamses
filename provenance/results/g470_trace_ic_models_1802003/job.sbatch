#!/bin/bash
#SBATCH --job-name=rar-trace-ic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_trace_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_trace_ic_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
target=$2
parent=$3
mode=$4
[[ $target =~ ^g[0-9]+$ && $parent =~ ^[0-9]+$ ]]
seed=$base/initial_conditions/${target}_seed_pair_$parent
out=$base/analysis/${target}_trace_ic_${mode}_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show zoom_trace_ic.sbatch)
cp "$0" job.sbatch
echo "$rev" >revision.txt
for script in zoom_trace_ic lcdm_g434_trace_density; do show "$script.py" >"$script.py"; done
cd "$seed"
sha256sum --strict --status -c inputs.sha256
case $mode in
models)
    grep -Fxq "${target^^}_SHARED_NOISE_Z99_PAIR_VERIFIED" COMPLETE
    sha256sum --strict --status -c artifacts.sha256
    awk '$2 ~ /^[lq]\/ics\/level_(008|012)\/ic_(refmap|deltab|velb[xyz])$/' fields.sha256 >"$out/fields.sha256"
    [[ $(wc -l <"$out/fields.sha256") == 20 ]]
    ;;
species)
    # MUSIC writes the two branches sequentially. This file is produced
    # only after the LCDM writer and its independent field validator exit.
    [[ -s l.json && -s noise.sha256 && ! -e FAILED ]]
    sha256sum l/ics/level_{008,012}/ic_{refmap,vel{b,c}{x,y,z}} >"$out/fields.sha256"
    ;;
*) exit 2 ;;
esac
sha256sum --strict --status -c "$out/fields.sha256"
cd "$out"
/home/kjhan/miniconda3/bin/python -sB zoom_trace_ic.py "$seed" "$target" "$mode" >report.json
(cd "$seed"; sha256sum --strict --status -c "$out/fields.sha256")
sha256sum "$seed"/{inputs.sha256,regions.json,points.txt,l.json} >seed.sha256
if [[ $mode == models ]]; then sha256sum "$seed"/{q.json,artifacts.sha256} >>seed.sha256; fi
sha256sum *.py job.sbatch revision.txt fields.sha256 seed.sha256 report.json >artifacts.sha256
echo "$target $mode TRACE_IC_VERIFIED" >COMPLETE

