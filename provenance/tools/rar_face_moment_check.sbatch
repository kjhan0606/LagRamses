#!/bin/bash
#SBATCH --job-name=rar-face-m-chk
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_face_moment_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_face_moment_check_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_face_moment_check.sbatch)
out=$base/rar_face_moment_check_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read archived native MPI exports only. No simulations, snapshots, backups or observed data. Under 10 MiB.' >policy.txt
show tools/rar_face_moment_check.py >task.py
ln -s /gpfs/kjhan/RAR_QUMOND/runs/rar_annuli_pair_1SL3ImZo archive
(cd archive
 grep -Fxq 1798232 jobid.txt
 grep -Fxq ANNULI_PAIR_FINISHED COMPLETE
 echo 'c33cf6f6c569f17ebe506a09c71a48755a52355c63a40a7fa33b464560664652  artifacts.sha256'|sha256sum --strict --status -c -
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 fields.sha256)
ln -s /gpfs/kjhan/RAR_QUMOND/runs/rar_face_moment_pair_lDpefoSr compact
(cd compact
 grep -Fxq 1798292 jobid.txt
 grep -Fxq FACE_MOMENT_PAIR_FINISHED COMPLETE
 echo '009de3b3bfb681e21391e8f5be209301d3a48ec0ac79d68bd09aba0fe5094130  artifacts.sha256'|sha256sum --strict --status -c -
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 fields.sha256)
cmp archive/staged.sha256 compact/staged.sha256
cmp archive/fixture.sha256 compact/fixture.sha256
sha256sum task.py job.sbatch revision.txt policy.txt {compact,archive}/{fields,artifacts}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FACE_MOMENT_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt budget.csv report.json >artifacts.sha256
echo FACE_MOMENT_VERIFIED >COMPLETE
