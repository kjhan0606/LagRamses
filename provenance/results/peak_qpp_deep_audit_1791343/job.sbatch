#!/bin/bash
#SBATCH --job-name=rar-qpp-deep-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_deep_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_deep_audit_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
src=$base/runs/peak_qpp_deep_q_1791224
root=$base/analysis/peak_qpp_deep_audit_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_qpp_deep_audit.sbatch")
cp "$0" job.sbatch
echo "$1" >revision.txt
(
    cd "$src"
    test -f FAILED && test ! -f COMPLETE
    grep -Fxq 5f137e8a3b431b95c50c9909d78d9fb2a012acf8 revision.txt
    cmp runner.sh <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_qpp_first.sh")
    sha256sum --strict --status -c inputs.sha256 staged.sha256
    for path in output_* backup_*; do
        [[ "$path" == output_policy.txt && -f "$path" ]] && continue
        if [[ -e "$path" || -L "$path" ]];then exit 1;fi
    done
    for i in {0..15};do
        f=rank_$i.log
        test -s "$f"
        if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$f";then exit 1;fi
    done
    sha256sum rank_*.log launcher.log
) >logs.sha256
cp "$src"/revision.txt simulation.txt
cp "$src"/{effective.nml,staged.sha256,inputs.sha256,output_policy.txt,AUDITED,timing.txt,*.py} .
for f in "$src"/*.json;do
    if [[ ${f##*/} != summary.json && ${f##*/} != checked.json ]];then cp "$f" .;fi
done
ln -s "$src"/rank_0.log .
git -C "$repo" show "$1:provenance/tools/peak_dual_mask.py" >peak_dual_mask.py
export OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
"$py" -EsB peak_dual_mask.py deep qumond >summary.json
"$py" -EsB peak_qpp_start.py deep q >checked.json
(cd "$src";sha256sum -c --strict --status "$root/logs.sha256")
sha256sum job.sbatch revision.txt simulation.txt effective.nml staged.sha256 inputs.sha256 output_policy.txt AUDITED timing.txt logs.sha256 *.json peak_dual_mask.py >artifacts.sha256
echo QPP_DEEP_RECHECK_VERIFIED >COMPLETE
