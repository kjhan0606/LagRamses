#!/bin/bash
#SBATCH --job-name=rar-g451-solver-phases
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_solver_phases_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_solver_phases_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
z=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
case $z in
    39) input=g451_z39_remap_replay_jkDLy3yM; parent=1921579; marker=G451_Z39_REMAP_REPLAY_VERIFIED ;;
    29) input=g451_q29_remap_chFAZcS2; parent=1924418; marker=G451_Q29_REMAP_VERIFIED ;;
    *) exit 2 ;;
esac
src=$base/analysis/$input
show(){ git -C "$repo" show "$rev:provenance/tools/g451_solver_phases.$1"; }
cmp "$0" <(show sbatch)
out=$base/analysis/g451_solver_phases_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
show py >measure.py
echo "$rev" >revision.txt
echo "Timing logs only. No snapshot reads, outputs or backups. Parent $parent" >policy.txt
(cd "$src"
 grep -Fxq "$marker" COMPLETE
 grep -Fxq "$parent" claimed/jobid
 sha256sum --strict --status -c artifacts.sha256
 for arm in {reference,remap}_{first,second};do
    (cd "$arm";sha256sum --strict --status -c logs.sha256)
 done)
sha256sum "$src"/{COMPLETE,comparison.json,artifacts.sha256,*/logs.sha256} >parents.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB measure.py "$src" "$z" >phases.json
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt measure.py policy.txt parents.sha256 phases.json >artifacts.sha256
echo "G451_SOLVER_PHASES_VERIFIED $z" >COMPLETE
