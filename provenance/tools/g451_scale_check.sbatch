#!/bin/bash
#SBATCH --job-name=rar-g451-scale-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_scale_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_scale_check_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_scale_check.sbatch)
old=$base/runs/g451_balance_hcU00Tu1
parent=$base/runs/g451_extend_q_1804769
out=$base/analysis/g451_scale_check_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
echo 'Recheck existing G451 restart diagnostics. No evolution, snapshots or backups.' >policy.txt
grep -Fxq 1892173 "$old/claimed/jobid"
test -s "$old/FAILED"
grep -Fq 'Run completed' "$old/balanced/rank_0.log"
test ! -e "$old/reference/rank_0.log"
(cd "$old"; sha256sum --strict --status -c staged.sha256 donors.sha256)
(cd "$parent"; grep -F '  rank_0.log' logs.sha256|sha256sum --strict --status -c -)
ln -s "$old/balanced" .
ln -s "$parent/rank_0.log" parent.log
sha256sum "$old"/{staged.sha256,donors.sha256,FAILED,balanced/rank_*.log,balanced/timing.txt} \
    "$base"/logs/g451_balance_1892173.err "$parent/rank_0.log" >parents.sha256
for name in g451_balance.py g451_scale.py g451_scale_check.py; do show "$name" >"$name"; done
cmp g451_balance.py "$old/g451_balance.py"
cp "$old"/{check_grafic_zoom_reader.py,check_qumond_cosmo_step.py} .
for m in l q; do
    if [[ $m == l ]];then d=$base/runs/g451_scale_l_wcWRzKgN; else d=$base/runs/g451_scale_q_Gh19waFr; fi
    (cd "$d"; sha256sum --strict --status -c inputs.sha256 parents.sha256)
    cmp g451_scale.py "$d/g451_scale.py"
    sha256sum "$d"/{inputs.sha256,parents.sha256,reference.txt,layout.json} >>parents.sha256
    mkdir "$m"
    cp "$d"/{reference.txt,layout.json} "$m/"
    ln -s "$d/output_00003" "$m/"
done
sha256sum job.sbatch revision.txt policy.txt *.py {l,q}/{layout.json,reference.txt} >inputs.sha256
for m in l q; do
    (cd "$m"; /home/kjhan/miniconda3/bin/python -sB ../g451_scale.py check)
done
/home/kjhan/miniconda3/bin/python -sB g451_scale_check.py
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 parents.sha256 diagnostics.json {l,q}/baseline.json >artifacts.sha256
echo G451_SCALE_CHECK_DIAGNOSED >COMPLETE
