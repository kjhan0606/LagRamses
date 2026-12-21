#!/bin/bash
#SBATCH --job-name=rar-tag-source
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/tag_source_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/tag_source_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/tag_source.sbatch)
out=$base/analysis/tag_source_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$mode" >mode.txt
show tools/peak_radial_capture.py >peak_radial_capture.py
show tools/tag_source.py >measure.py
show results/tag_freeze_1801400/endpoints.npz >endpoints.npz
show results/peak_hard_cone_1801234/summary.json >geometry.json
show tools/lcdm_g205_spatial_refinement_z49.py >lcdm_g205_spatial_refinement_z49.py
check(){
 local name=$1 dir=$2 id=$3 marker=$4
 ln -s "$base/runs/$dir" "$name"
 grep -Fxq "$marker" "$name/COMPLETE"
 grep -Fxq "$id" "$name/jobid.txt"
 test ! -e "$name/FAILED"
 (cd "$name"; sha256sum --strict --status -c artifacts.sha256 logs.sha256)
 sha256sum "$name"/{artifacts,logs}.sha256 >>parents.sha256
}
case "$mode" in baseline|joint) ;; *) exit 2;; esac
check r12 peak_origin9_q_oSa72QFt 1798055 'Z9_ORIGIN_VERIFIED q'
cmp r12/artifacts.sha256 <(show results/peak_origin9_q_1798055/artifacts.sha256)
if [[ $mode != baseline ]];then
 check r24 peak_origin9_q_ewRyPhgl 1801210 'Z9_RADIAL_ORIGIN_VERIFIED q r24'
 cmp r12/effective.nml r24/effective.nml
fi
if [[ $mode == joint ]];then
 check minus_z peak_origin9_q_KVGGRMLJ 1801040 'Z9_SECTOR_ORIGIN_VERIFIED q -z'
 cmp r12/effective.nml minus_z/effective.nml
fi
/home/kjhan/miniconda3/bin/python -sB measure.py "$mode" >summary.json
sha256sum job.sbatch endpoints.npz geometry.json measure.py peak_radial_capture.py lcdm_g205_spatial_refinement_z49.py revision.txt mode.txt parents.sha256 summary.json >artifacts.sha256
echo "TAG_SOURCE_VERIFIED $mode" >COMPLETE
