#!/bin/bash
#SBATCH --job-name=rar-supply3
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_supply3_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_supply3_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_supply3.sbatch)
out=$base/analysis/peak_supply3_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
mode=$2
show tools/peak_supply3.py >task.py
show tools/peak_idtrace.py >peak_idtrace.py
show tools/lcdm_g434_trace_density.py >lcdm_g434_trace_density.py
show results/peak_idtrace_1799907/summary.json >initial.json
echo "Gas and CDM at the original centre, $mode. Analysis only. No snapshots or backups. 512 MiB." >policy.txt
show peak_idtrace_plan_2026-12-21.md >plan.md
sha256sum *.py policy.txt plan.md job.sbatch revision.txt initial.json >inputs.sha256
if [[ $mode == initial ]];then
    show results/peak_origin_overlap_1798064/summary.json >overlap.json
    ln -s "$base/runs/peak_tag9_q_SPVcu8Qf" q
    ln -s "$base/runs/peak_tag9_l_ZtGjSYj6" l
    (cd "$base/initial_conditions/peak_r2_zoom_1799475"
     cmp artifacts.sha256 <(show results/peak_r2_zoom_1799475/artifacts.sha256)
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
else
    [[ $mode == final ]]
    show results/peak_supply3_$3/summary.json >reference.json
    ln -s "$base/analysis/peak_idtrace_1799921" trace
    ln -s "$base/analysis/peak_origin_overlap_1798876" pair
    grep -Fxq IDTRACE_PARENT trace/COMPLETE
    grep -Fxq b533ec1c6831b2e3b29277002dd19697d9d79878 trace/revision.txt
    grep -Fxq "Z9_OVERLAP_VERIFIED final" pair/COMPLETE
    for src in trace pair;do
        (cd "$src"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        sha256sum "$src/artifacts.sha256" >>inputs.sha256
    done
    cp pair/summary.json overlap.json
    for b in q l;do
        ln -s "$PWD/pair/$b" "$b"
        grep -Fxq "Z9_ORIGIN_VERIFIED $b" "$b/COMPLETE"
        (cd "$b";sha256sum --strict --status -c artifacts.sha256)
        sha256sum "$b/summary.json" >>inputs.sha256
    done
    sha256sum reference.json >>inputs.sha256
fi
sha256sum overlap.json {q,l}/ic8/{ic_deltab,ic_pvar_00013} >>inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt plan.md job.sbatch policy.txt summary.json inputs.sha256 >artifacts.sha256
echo "SUPPLY3_VERIFIED $mode" >COMPLETE
