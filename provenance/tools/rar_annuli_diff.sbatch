#!/bin/bash
#SBATCH --job-name=rar-annuli-diff
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_annuli_diff_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_annuli_diff_%j.err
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
cmp "$0" <(show tools/rar_annuli_diff.sbatch)
out=$base/rar_annuli_diff_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read archived native MPI exports only. No simulations, snapshots, backups or observed data. Under 10 MiB.' >policy.txt
show tools/rar_annuli_diff.py >task.py
copy_table(){
    local src=results/rar_fire_$1 file=$2.csv dest=$3.csv expected
    expected=$(show "$src/artifacts.sha256" | awk -v f="$file" '$2==f{print $1}')
    [[ $expected =~ ^[0-9a-f]{64}$ ]]
    show "$src/$file" > "$dest"
    echo "$expected  $dest" | sha256sum --strict --status -c -
}
ln -s /gpfs/kjhan/RAR_QUMOND/runs/rar_annuli_pair_1SL3ImZo pair
(cd pair
 grep -Fxq 1798232 jobid.txt
 grep -Fxq ANNULI_PAIR_FINISHED COMPLETE
 echo 'c33cf6f6c569f17ebe506a09c71a48755a52355c63a40a7fa33b464560664652  artifacts.sha256'|sha256sum --strict --status -c -
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 fields.sha256)
ref=$base/analysis/rar_annuli_check_1798255
(cd "$ref";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$ref/terms.csv" .
echo 'c1a4c3a847587d1c47b6a845c8d6aa1be0c59d674e5280d342234ca809ca234b  terms.csv'|sha256sum --strict --status -c -
sha256sum task.py job.sbatch revision.txt terms.csv policy.txt pair/{fields,artifacts}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq ANNULI_CONTRAST_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt terms.csv contrast.csv contrast.json >artifacts.sha256
echo ANNULI_CONTRAST_VERIFIED >COMPLETE
