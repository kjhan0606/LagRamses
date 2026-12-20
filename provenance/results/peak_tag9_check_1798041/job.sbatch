#!/bin/bash
#SBATCH --job-name=rar-tag9-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_tag9_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_tag9_check_%j.err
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
cmp "$0" <(show tools/peak_tag9_check.sbatch)
out=$base/analysis/peak_tag9_check_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
echo "Two-step passive tag log replay. No solver, snapshot or backup." >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
py=/home/kjhan/miniconda3/bin/python
show tools/peak_tag9.py >task.py
sha256sum job.sbatch revision.txt task.py policy.txt >inputs.sha256
for branch in l q;do
 if [[ $branch == l ]];then
    target=/gpfs/kjhan/RAR_QUMOND/runs/peak_tag9_l_vySTOnAH
    id=1798011
    source_rev=7cd6521287b81f75e5e528bcb26f13f43a5fb3a8
    nt=8
 else
    target=/gpfs/kjhan/RAR_QUMOND/runs/peak_tag9_q_SPVcu8Qf
    id=1798018
    source_rev=16cc6e83612ca7282c1f126994041facff86376c
    nt=16
 fi
 ln -s "$target" "$branch"
 (
    cd "$target"
    grep -Fxq "$source_rev" revision.txt
    grep -Fxq "$id" jobid.txt
    cmp job.sbatch <(git -C "$repo" show "$source_rev:provenance/tools/peak_tag9.sbatch")
    cmp task.py "$out/task.py"
    cmp effective.nml reference/effective.nml
    sha256sum --strict --status -c inputs.sha256 staged.sha256
    shopt -s nullglob
    files=(output_* backup_*)
    test "${#files[@]}" -eq 0
    logs=(rank_*.log)
    test "${#logs[@]}" -eq "$nt"
    for f in "${logs[@]}";do
        if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' "$f"; then exit 1;fi
    done
    export PYTHONPATH="$target/tests:$target/provenance/tools"
    if [[ $branch == l ]];then
        grep -Fq 'assert not sys.argv[2:] and any(row["changed"] for row in rows)' "$base/logs/peak_tag9_1798011.err"
        "$py" -sB check.py |cmp - transport.json
        "$py" -IsB provenance/tools/peak_limit_check.py 2 --startup |cmp - limit.json
        cmp limit.json reference/limit.json
    else
        grep -Fxq "Z9_TAG_GATE_VERIFIED q" COMPLETE
        sha256sum --strict --status -c artifacts.sha256 logs.sha256
    fi
    "$py" -IsB task.py "$branch" audit >"$out/$branch.json"
 )
 sha256sum "$branch"/{rank_*.log,origin.json,inputs.sha256,transport.json,effective.nml,reference/rank_0.log} >>inputs.sha256
done
sha256sum l/{limit.json,check.py} >>inputs.sha256
"$py" -IsB - <<'PY' >summary.json
import json
s = {k:json.load(open(k+".json")) for k in ("q","l")}
assert s["q"]["receipt"]["mask_sha256"] == s["l"]["receipt"]["mask_sha256"]
print(json.dumps(s,indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch task.py revision.txt policy.txt summary.json inputs.sha256 q.json l.json >artifacts.sha256
echo TAG9_CHECK_VERIFIED >COMPLETE
