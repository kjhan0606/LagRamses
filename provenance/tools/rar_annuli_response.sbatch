#!/bin/bash
#SBATCH --job-name=rar-ann-resp
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_annuli_response_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_annuli_response_%j.err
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
cmp "$0" <(show tools/rar_annuli_response.sbatch)
out=$base/rar_annuli_response_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read archived compact tables only. No simulations, snapshots, backups or observed data. Under 10 MiB.' >policy.txt
show tools/rar_annuli_response.py >task.py
for case in llf hllc;do
    if test "$case" = llf;then
        src=results/rar_face_moment_pair_1798292
        digest=009de3b3bfb681e21391e8f5be209301d3a48ec0ac79d68bd09aba0fe5094130
    else
        src=results/rar_annuli_hllc_1798331
        digest=cb97050fe8d3bbc56a6051042b9da5dc40eef643ed0b123df9ccd44dcd081f64
    fi
    mkdir -p "$case"/{qumond,newton}
    (cd "$case"
     show "$src/artifacts.sha256" >artifacts.sha256
     echo "$digest  artifacts.sha256"|sha256sum --strict --status -c -
     while read -r hash file;do show "$src/$file" >"$file";done <artifacts.sha256
     sha256sum --strict --status -c artifacts.sha256)
done
cmp llf/fixture.sha256 hllc/fixture.sha256
sha256sum task.py job.sbatch revision.txt policy.txt {llf,hllc}/artifacts.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq SOLVER_RESPONSE_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt solver.csv response.json >artifacts.sha256
echo SOLVER_RESPONSE_VERIFIED >COMPLETE
