#!/bin/bash
#SBATCH --job-name=rar-tag-align
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/tag_align_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/tag_align_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/tag_align_$SLURM_JOB_ID
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/tag_align.sbatch)
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
ln -s "$base/runs/peak_origin9_q_oSa72QFt" q
ln -s "$base/runs/peak_origin9_l_qmLCDOe5" l
show results/peak_origin_overlap_1798876/summary.json >prior.json
for b in q l; do
    id=1798055
    if [[ $b == l ]]; then id=1798873; fi
    (cd "$b"
     grep -Fxq "$id" jobid.txt
     grep -Fxq "Z9_ORIGIN_VERIFIED $b" COMPLETE
     test ! -e FAILED
     sha256sum --strict --status -c artifacts.sha256)
done
show results/peak_origin_overlap_1798876/inputs.sha256 | grep -E '  [ql]/(summary.json|artifacts.sha256)$' >parents.sha256
test "$(wc -l <parents.sha256)" -eq 4
sha256sum --strict --status -c parents.sha256
show tools/lcdm_g205_spatial_refinement_z49.py >lcdm_g205_spatial_refinement_z49.py
show tools/tag_align.py >measure.py
/home/kjhan/miniconda3/bin/python -sB measure.py >summary.json
sha256sum job.sbatch revision.txt parents.sha256 prior.json measure.py lcdm_g205_spatial_refinement_z49.py summary.json >artifacts.sha256
echo TAG_ALIGNMENT_VERIFIED >COMPLETE
