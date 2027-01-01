#!/bin/bash
#SBATCH --job-name=rar-g451-gas-growth
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_gas_growth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_gas_growth_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
test "$(git -C "$repo" rev-parse --show-toplevel)" = "$repo"
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_gas_growth.sbatch)
out=$base/analysis/g451_gas_growth_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Use compact tables only. Zero hydro runs, snapshots and backups.' >policy.txt
for name in g451_gas_growth.py test_g451_gas_growth.py; do show "tools/$name" >"$name"; done
ic=$base/analysis/g451_trace_pair_1922108
pair=$base/analysis/g451_ic_resolution_compare_1915730
seed=$base/initial_conditions/g451_l13_ic_pair_1912083
reader=$base/initial_conditions/g451_reader_inputs_1914681
check(){
    local dir=$1 marker=$2 version=$3
    (cd "$dir"; test ! -e FAILED
     grep -Fxq "$marker" COMPLETE
     grep -Fxq "$version" revision.txt
     sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$dir"/{COMPLETE,revision.txt,artifacts.sha256} >>parents.sha256
}
check "$ic" G451_Z99_TRACE_PAIR_VERIFIED 3cad127f884538c0d9102cc024fa832d493fa869
check "$pair" 'G451_IC_RESOLUTION_VERIFIED compare' 97a5e46b720096faf235ac646416ea4a2c8bb86c
cmp "$pair/parent_cells.csv.gz" <(show results/g451_region_history_1860287/parent_cells.csv.gz)
cmp "$seed/artifacts.sha256" <(show results/g451_l13_ic_pair_1912083/artifacts.sha256)
grep -Fxq "$(sha256sum "$reader/artifacts.sha256")" "$pair/initial_inputs.sha256"
(cd "$reader"; grep -F '  views.sha256' artifacts.sha256 | sha256sum --strict --status -c -)
(cd "$seed"; grep -E '  (l|q)\.json$' artifacts.sha256 | sha256sum --strict --status -c -
 sha256sum --strict --status -c "$ic/parents.sha256")
sha256sum "$seed"/{points.txt,l.json,q.json} "$reader/views.sha256" >>parents.sha256
cp "$seed"/{points.txt,l.json,q.json} "$reader/views.sha256" "$ic"/{report.json,selected.sha256} \
    "$pair"/{comparison.json,parent_cells.csv.gz} .
show results/g451_region_history_1860287/region_history.json >region_history.json
show results/g451_trace_ic_models_1802002/report.json >original.json
sha256sum job.sbatch revision.txt policy.txt parents.sha256 *.py *.json points.txt \
    parent_cells.csv.gz selected.sha256 views.sha256 >inputs.sha256
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB test_g451_gas_growth.py -v >tests.log 2>&1
"$py" -sB g451_gas_growth.py >growth.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 tests.log growth.json >artifacts.sha256
echo G451_GAS_GROWTH_VERIFIED >COMPLETE
