#!/bin/bash
#SBATCH --job-name=rar-g451-rank-overlap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_rank_overlap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_rank_overlap_%j.err
# Read existing logs and checkpoint headers. Recheck the full parent hashes.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
runs=$base/runs
rev=$1
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_rank_overlap.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_rank_overlap_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
cat >parents.sha256 <<EOF
879004b982502080b9df10c0e06cdb107e65ddcf389db8aa472a23551265c285  $runs/g451_extend_l_1804770/artifacts.sha256
ea914b4762f0295add8e8c88a9e7b2e03dee0f48ef583069e0fab9590863f4b6  $runs/g451_step621_q_1804835/artifacts.sha256
6463f3691df77a83bc67af0e5930f4f0622674bc002424ff32846662830a3853  $runs/g451_l4_8_awQucDDa/artifacts.sha256
68d7708f721e267299fab78a0bf3416765287b3617a4571deb9df5ee87d83fbb  $runs/g451_direct32_twkJaQ0h/artifacts.sha256
3a0934215c2a7d5b09ddd1d765fa5eb34407425a5d8d490a42211ee5e9f482a0  $runs/g451_q4_16_h73MXTue/artifacts.sha256
4bcf8ab8efae3c92a9b1732d91df95e5a30c65016f71a8ce2c9f1ffeab1dbf45  $runs/g451_q4_64_4ZTDvKPM/artifacts.sha256
f153a90ef9300175462764b5a28a55a151065f86f37ae86c529ebac492863b1c  $runs/zoom_q_aout_1804858/artifacts.sha256
EOF
sha256sum --strict --status -c parents.sha256
for d in g451_extend_l_1804770 g451_step621_q_1804835 g451_l4_8_awQucDDa g451_direct32_twkJaQ0h \
         g451_q4_16_h73MXTue g451_q4_64_4ZTDvKPM zoom_q_aout_1804858; do
    (cd "$runs/$d"
     test -s COMPLETE; test ! -e FAILED
     sha256sum --strict --status -c artifacts.sha256
     case "$d" in
         zoom*) sha256sum --strict --status -c checkpoints.sha256 ;;
         g451*) sha256sum --strict --status -c logs.sha256 inputs.sha256
                if test -e checkpoint.sha256;then sha256sum --strict --status -c checkpoint.sha256;fi ;;
     esac)
done
cp "$runs/g451_step621_q_1804835"/{check_grafic_zoom_reader.py,check_qumond_cosmo_step.py} .
for key in zoom_resume zoom_rank_replay test_g451_rank_overlap;do show "$key.py" >"$key.py";done
sha256sum job.sbatch revision.txt parents.sha256 *.py >inputs.sha256
unset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB test_g451_rank_overlap.py "$runs"
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 inputs.sha256 comparison.json >artifacts.sha256
echo G451_RANK_OVERLAP_VERIFIED >COMPLETE
