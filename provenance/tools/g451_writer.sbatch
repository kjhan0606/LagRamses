#!/bin/bash
#SBATCH --job-name=rar-g451-writer
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_writer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_writer_%j.err
# Read-only regression with the exact input of 1895769, its correction and native parents.
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
b=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ && $# == 1 ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_writer.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$b/project_identity.json"
test "$(df -B1 --output=avail "$b"|tail -1)" -gt 67108864
out=$b/analysis/g451_writer_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
for f in g451_writer.py test_g451_writer.py; do show "$f" >"$f"; done
cat >parents.sha256 <<EOF
879004b982502080b9df10c0e06cdb107e65ddcf389db8aa472a23551265c285  $b/runs/g451_extend_l_1804770/artifacts.sha256
ea914b4762f0295add8e8c88a9e7b2e03dee0f48ef583069e0fab9590863f4b6  $b/runs/g451_step621_q_1804835/artifacts.sha256
5d10e88d46da0eed67d64836474997bae6e5313dc20591dfc28273da854acc85  $b/analysis/g451_repack_1895712/artifacts.sha256
9d1f04669139202cd62736accb29b35b30f727acfad066643ce0d1578e396353  $b/analysis/g451_repack_1896246/artifacts.sha256
EOF
sha256sum --strict --status -c parents.sha256
for dir in "$b"/runs/{g451_extend_l_1804770,g451_step621_q_1804835} "$b"/analysis/g451_repack_{1895712,1896246}; do
    (cd "$dir"
     test -s COMPLETE && test ! -e FAILED || exit 1
     grep -Fxq "$(sha256sum checkpoint.sha256)" artifacts.sha256
     sha256sum --strict --status -c checkpoint.sha256
     awk -v root="$dir/" '{print $1"  "root$2}' checkpoint.sha256) >>checkpoints.sha256
done
sha256sum revision.txt job.sbatch *.py parents.sha256 checkpoints.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB test_g451_writer.py "$b" >comparison.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum revision.txt job.sbatch inputs.sha256 parents.sha256 checkpoints.sha256 comparison.json >artifacts.sha256
echo G451_WRITER_VERIFIED >COMPLETE
