#!/bin/bash
#SBATCH --job-name=rar-z9-union
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_union_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_union_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
[[ $rev =~ ^[0-9a-f]{40}$ ]]
source_at_revision(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(source_at_revision tools/peak_z9_union.sbatch)
out=$base/analysis/peak_z9_union_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
trap 'echo "$LINENO" >FAILED' ERR
echo "Read GRAFIC gas and CDM IDs at the archived z9 peaks. No RAMSES run, dumps or backups. Compact tables and origin masks only." >policy.txt
test "$(df -B1 --output=avail . |tail -1)" -gt 536870912
show(){ source_at_revision "$1"; }
stage(){
    local parent=$1 name=$2 dest=${3:-$2}
    show "results/$parent/$name" >"$dest"
    show "results/$parent/artifacts.sha256" | awk -v f="$name" -v dest="$dest" '$2==f{print $1 "  " dest}' |
        sha256sum --strict --status -c -
}
for file in peak_idtrace peak_z9_union lcdm_g434_trace_density; do
    show "tools/$file.py" >"$file.py"
done
show tools/peak_z9_pair.sh >pair.sh
show results/peak_z9_peaks_1798823/COMPLETE | grep -Fxq 'Z9_PEAKS_VERIFIED pair'
show results/peak_idtrace_1799921/COMPLETE | grep -Fxq IDTRACE_PARENT
stage peak_z9_peaks_1798823 catalogue.npz
stage peak_z9_peaks_1798823 inputs.sha256 peaks.sha256
stage peak_idtrace_1799921 summary.json reference.json
stage peak_idtrace_1799921 origins.csv reference.csv
stage peak_idtrace_1799921 inputs.sha256 trace.sha256
ln -s "$base/runs/peak_idmap_tEkUg3xX" start
grep -E '  start/' trace.sha256 | sha256sum --strict --status -c -
(cd start; test ! -e FAILED; grep -Fxq INITIAL_CDM_WRITTEN COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 full.sha256)
bash pair.sh "$repo" "$base"
cmp start/ramses_final3d l/ramses_final3d
cmp <(grep '  ic8/ic_' l/inputs.sha256 | sort) <(grep '  ic8/ic_' start/inputs.sha256 | sort)
grep -E '  [lq]/' peaks.sha256 >parents.sha256
test "$(wc -l <parents.sha256)" == 10
sha256sum --strict --status -c parents.sha256
sha256sum *.py job.sbatch revision.txt policy.txt pair.sh reference.* catalogue.npz \
    peaks.sha256 trace.sha256 parents.sha256 start/{inputs,artifacts,full}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB peak_z9_union.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch policy.txt parents.sha256 inputs.sha256 selection.csv \
    traces.npz summary.json >artifacts.sha256
echo Z9_UNION_VERIFIED >COMPLETE
