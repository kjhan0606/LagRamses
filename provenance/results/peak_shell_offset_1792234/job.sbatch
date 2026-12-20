#!/bin/bash
#SBATCH --job-name=rar-shell-offset
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_shell_offset_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_shell_offset_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_shell_offset.sbatch)
out=$base/analysis/peak_shell_offset_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
show tools/peak_shell_offset.py >audit.py
p=peak_contraction_resolution_1792216
(cd "$base/analysis/$p"
 grep -Fxq CONTRACTION_PILOT_MEASURED COMPLETE
 cmp artifacts.sha256 <(show "results/$p/artifacts.sha256")
 sha256sum --strict --status -c artifacts.sha256)
cp "$base/analysis/$p/summary.json" pilot.json
epoch(){
    local k=$1 mode=$2 site=l_PP id d
    echo "$k" >>epochs.txt
    for id in "$3" "$4";do
        d=$base/analysis/peak_shell_contraction_$id
        (cd "$d"
         if [[ $k == 8 ]];then
             grep -Fxq "CONTRAST_TERMS_VERIFIED $site early" COMPLETE
             grep -Fxq 077b2ef8bd9e9395e0a13290b5e28a4b73111db6 revision.txt
         else
             grep -Fxq "SHELL_CONTRACTION_MEASURED $site $mode" COMPLETE
             grep -Fxq f70c1a52cd3db6d01c80358def8da8bcb4c38b25 revision.txt
         fi
         cmp peak_shell_contraction.py <(show tools/peak_shell_contraction.py)
         sha256sum --strict --status -c artifacts.sha256)
        sha256sum "$d"/{artifacts.sha256,summary.json} >>inputs.sha256
        cp "$d/summary.json" "${k}_$site.json"
        site=q_PP
    done
}
epoch 8 early 1792212 1792213
if [[ $2 != 8 ]];then epoch 160 late 1792222 1792223;fi
if [[ $2 == 320 ]];then epoch 320 320 1792224 1792225;fi
test "$(tail -1 epochs.txt)" = "$2"
/home/kjhan/miniconda3/bin/python -IsB audit.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt epochs.txt audit.py inputs.sha256 *.json >artifacts.sha256
echo "SHELL_OFFSETS_VERIFIED $2" >COMPLETE
