#!/bin/bash
#SBATCH --job-name=rar-radial-capture
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_radial_capture_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_radial_capture_%j.err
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
cmp "$0" <(show tools/peak_radial_capture.sbatch)
out=$base/analysis/peak_radial_capture_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$mode" >mode.txt
show tools/peak_radial_capture.py >measure.py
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
case "$mode" in baseline|radial|joint) ;; *) exit 2;; esac
check r12 peak_origin9_q_oSa72QFt 1798055 'Z9_ORIGIN_VERIFIED q'
cmp r12/artifacts.sha256 <(show results/peak_origin9_q_1798055/artifacts.sha256)
if [[ $mode != baseline ]];then
 radial_dir=${3:-peak_origin9_q_ewRyPhgl}
 radial_job=${4:-1801210}
 [[ $radial_dir =~ ^peak_origin9_q_[a-zA-Z0-9]{8}$ && $radial_job =~ ^[0-9]+$ ]]
 check r24 "$radial_dir" "$radial_job" 'Z9_RADIAL_ORIGIN_VERIFIED q r24'
 cmp r24/job.sbatch <(git -C "$repo" show "$(cat r24/revision.txt):provenance/tools/peak_origin9.sbatch")
 cmp r24/origin.json <(show results/peak_tag9_q_1801209/origin.json)
 cmp r24/ramses_final3d r12/ramses_final3d
 sha256sum r24/{jobid.txt,origin.json,revision.txt,job.sbatch} >>parents.sha256
 cmp r12/effective.nml r24/effective.nml
fi
if [[ $mode == joint ]];then
 check minus_z peak_origin9_q_KVGGRMLJ 1801040 'Z9_SECTOR_ORIGIN_VERIFIED q -z'
 cmp r12/effective.nml minus_z/effective.nml
fi
/home/kjhan/miniconda3/bin/python -sB measure.py "$mode" >summary.json
sha256sum job.sbatch measure.py lcdm_g205_spatial_refinement_z49.py revision.txt mode.txt parents.sha256 summary.json >artifacts.sha256
echo "RADIAL_CAPTURE_VERIFIED $mode" >COMPLETE
