#!/bin/bash
#SBATCH --job-name=rar-replay-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_replay_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_replay_check_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
run=$base/runs
a=$run/peak_l_replay_UY9JnHyo
b=$run/peak_q_replay_SbHphePJ
old=$run/peak_l_p3r_AddKbgNh
ref=$run/peak_qmpi_1791797
out=$base/analysis/peak_replay_check_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/peak_replay_check.sbatch)
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in peak_l_replay peak_l_p3_audit peak_replay_check;do show provenance/tools/$f.py > "$f.py";done
for f in check_grafic_zoom_reader check_qumond_cosmo_step;do show tests/$f.py > "$f.py";done
for path in "$a" "$b";do
    (cd "$path";grep -Fxq REVERSE_REPLAY_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 logs.sha256 inputs.sha256)
done
for path in "$old" "$ref";do
    (cd "$path";sha256sum --strict --status -c artifacts.sha256 logs.sha256)
done
sha256sum job.sbatch revision.txt *.py "$a"/{logs,artifacts}.sha256 "$b"/{logs,artifacts}.sha256 "$old/logs.sha256" "$ref/logs.sha256" > inputs.sha256
/home/kjhan/miniconda3/bin/python -sB peak_replay_check.py "$a" "$old/continuous" "$b" "$ref/resume" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt summary.json inputs.sha256 >artifacts.sha256
echo REPLAY_LOG_CHECKS_VERIFIED > COMPLETE
