#!/bin/bash
#SBATCH --job-name=rar-g451-rates
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_rates_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_rates_%j.err
# Read-only. Never alter production, write a snapshot or promote a faster binary.
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ && $mode =~ ^(reference|terminal)$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_rates.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_rates_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$mode" >mode.txt
for script in g451_rates.py g451_scale.py zoom_checkpoint_outlook.py;do show "$script" >"$script";done
trial=$base/runs/g451_scale_l_hNtrn6di
orig=$base/analysis/g451_scale_check_1895780
cat >parents.sha256 <<EOF
59df082f50353175cfb83501574e2fe9e0376797206542e181984f5d78c0b186  $base/runs/g451_scale_l_Z6yTUWH0/inputs.sha256
1cdb4bc2628316fa25aa894aca6deddc2cfd86ce3cbaec3fe50d5d6248dbe48b  $trial/inputs.sha256
4c5233a1f4577ef1205c73cbb84cec0d91973f3eed49045bc9abe5ed0537e2d4  $base/runs/g451_scale_q_Gh19waFr/inputs.sha256
414da8aea8fe984fe524df2dcfab88d3926972aa08de26fdb75db57978261476  $base/runs/g451_scale_q_JHWEUdUQ/inputs.sha256
30441526f3ff33046535c0b3d2333b13e87438eb229647fd451a3dc0cadee446  $orig/l/baseline.json
26f094c161c2dce174a0b4be1c935902cb618c6b8822f5c9bec1de73c4ef35ef  $orig/q/baseline.json
196b943ebcf6463b6ee300b90ab60b88faf18b717940d947d5ce79d17cbae74f  $base/analysis/g451_budget_1890312/budget.json
ee40ee1e2b8866d4f07de3b20d2a7d65e8fcdd3a06bc74cc642ff1aba24ae336  $base/runs/g451_step621_l_1804836/inputs.sha256
EOF
sha256sum --strict --status -c parents.sha256
(cd "$base/runs/g451_step621_l_1804836";sha256sum --strict --status -c inputs.sha256)
cp "$trial"/{check_grafic_zoom_reader.py,check_qumond_cosmo_step.py} .
cmp g451_scale.py "$trial/g451_scale.py"
for m in q l;do cp "$orig/$m/baseline.json" "${m}_measured.json";done
cp "$base/analysis/g451_budget_1890312/budget.json" .
for item in 1896315:l_Z6yTUWH0 1896551:l_hNtrn6di 1895771:q_Gh19waFr 1896552:q_JHWEUdUQ; do
    id=${item%:*}
    src=$base/runs/g451_scale_${item#*:}
    (cd "$src";sha256sum --strict --status -c inputs.sha256 parents.sha256)
    cmp "$src/check_qumond_cosmo_step.py" check_qumond_cosmo_step.py
    cmp "$src/check_grafic_zoom_reader.py" check_grafic_zoom_reader.py
    mkdir "$id"
    ln -s "$src" "$id/run"
    ln -s "$src/output_00003" "$id/output_00003"
    cp "$src"/{layout.json,reference.txt} "$id/"
    if [[ $mode == terminal ]]; then
        if [[ -e $src/claimed/jobid ]];then grep -Fxq "$id" "$src/claimed/jobid";fi
        if [[ -e $src/COMPLETE ]];then
            grep -Fxq "$id" "$src/claimed/jobid"
            (cd "$src";sha256sum --strict --status -c artifacts.sha256 logs.sha256)
        fi
        for f in rank_0.log comparison.json overlap.json artifacts.sha256 logs.sha256; do
            if test -e "$src/$f";then sha256sum "$src/$f" >>parents.sha256;fi
        done
    fi
done
for m in 1896315:1896551 1895771:1896552;do
    for f in reference.txt effective.nml ramses_final3d zoom_hydro_runtime.sh;do
        cmp "${m%:*}/run/$f" "${m#*:}/run/$f"
    done
done
date -Is >timestamp.txt
sacct -P -j 1804835,1804836,1896315,1896551,1895771,1896552 \
 -o JobID,JobName,State,ExitCode,Submit,Start,End,ElapsedRaw,AllocCPUS,ReqMem,MaxRSS,NTasks,NodeList >slurm.psv
sha256sum job.sbatch revision.txt timestamp.txt mode.txt slurm.psv parents.sha256 *.py *.json \
    [0-9]*/{reference.txt,layout.json} >inputs.sha256
for id in 1896315 1896551 1895771 1896552; do
    (cd "$id"; /home/kjhan/miniconda3/bin/python -sB ../g451_scale.py check)
done
/home/kjhan/miniconda3/bin/python -sB g451_rates.py "$mode"
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum revision.txt job.sbatch mode.txt timestamp.txt slurm.psv parents.sha256 inputs.sha256 \
    rates.json [0-9]*/baseline.json >artifacts.sha256
echo "G451_RATES_RECORDED_$mode" >COMPLETE
