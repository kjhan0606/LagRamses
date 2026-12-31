#!/bin/bash
#SBATCH --job-name=rar-g451-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:05:00
#SBATCH --mem=1G
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_budget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_budget_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[a-f0-9]{40}$ && ( $mode == history || $mode == z29 ) ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_budget.sbatch)
out=$base/analysis/g451_budget_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_budget zoom_checkpoint_outlook; do
    show "provenance/tools/$f.py" >"$f.py"
done
py(){ /home/kjhan/miniconda3/bin/python -sB "$@"; }
runs=(resume_l_1802556 resume_q_1802555 extend_l_1804770 extend_q_1804769 step621_q_1804835)
if [[ $mode == z29 ]]; then
    runs+=(step621_l_1804836 z39_l_1804895 z39_q_1907888)
fi
ids=()
for name in "${runs[@]}"; do
    ids+=("${name##*_}")
    dir=$base/runs/g451_$name
    (cd "$dir"
     sha256sum --strict --status -c artifacts.sha256
     grep -Fxq "$(sha256sum rank_0.log)" logs.sha256
     grep -Fxq "$(sha256sum effective.nml)" inputs.sha256
     grep -E '  output_[0-9]+/info_[0-9]+[.]txt$' checkpoint.sha256 | sha256sum --strict --status -c -)
    sha256sum "$dir"/{COMPLETE,artifacts.sha256,logs.sha256,checkpoint.sha256,summary.json,policy.json} >>parents.sha256
done
sacct -XP -j "$(IFS=,; echo "${ids[*]}")" -o JobIDRaw,State,ElapsedRaw,AllocCPUS >accounting.txt
extra=()
if [[ $mode == z29 ]]; then
    show provenance/tools/zoom_resume.py >zoom_resume.py
    for f in check_qumond_cosmo_step check_grafic_zoom_reader; do show "tests/$f.py" >"$f.py"; done
    # Only prepare candidate decks. No MPI launch, copying or reading gas fields.
    q=$base/runs/g451_z39_q_1907888
    l=$base/runs/g451_z39_l_1804895
    mkdir q l
    (cd q; py ../zoom_resume.py z29 q "$q" >policy.json)
    (cd l; py ../zoom_resume.py z29 l "$l" "$q/summary.json" >policy.json)
    extra=(q/effective.nml l/effective.nml q/policy.json l/policy.json)
fi
py g451_budget.py "$mode" >budget.json
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt *.py accounting.txt parents.sha256 budget.json "${extra[@]}" >artifacts.sha256
echo "G451_BUDGET_VERIFIED $mode" >COMPLETE
