#!/bin/bash
#SBATCH --job-name=rar-hard-cone
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_hard_cone_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_hard_cone_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_hard_cone.sbatch)
out=$base/analysis/peak_hard_cone_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$mode" >mode.txt
show tools/peak_hard_cone.py >task.py
show tools/lcdm_g434_trace_density.py >lcdm_g434_trace_density.py
if [[ $mode == geometry ]];then
 for ref in 'r12 peak_origin9_q_oSa72QFt 1798055' 'r24 peak_tag9_q_tYvq2BUr 1801209' 'mz peak_tag9_q_kgmkhMs1 1801039';do
  read -r name dir id <<< "$ref"
  ln -s "$base/runs/$dir" "$name"
  grep -Fxq "$id" "$name/jobid.txt"
  test -e "$name/COMPLETE" && test ! -e "$name/FAILED"
  (cd "$name"; sha256sum --strict --status -c artifacts.sha256
   awk '$2=="ic8/ic_deltab" || $2=="ic8/ic_pvar_00013"' inputs.sha256 >"$out/$name.input"
   test "$(wc -l <"$out/$name.input")" = 2
   sha256sum --strict --status -c "$out/$name.input")
  sha256sum "$name"/{jobid.txt,origin.json,artifacts.sha256} >>parents.sha256
 done
else
 [[ $mode == limits && $3 =~ ^[0-9]+$ && $4 =~ ^[0-9]+$ ]]
 for ref in "geometry peak_hard_cone_$3 HARD_CONE_VERIFIED" "joint peak_radial_capture_$4 RADIAL_CAPTURE_VERIFIED";do
  read -r name dir token <<< "$ref"
  p=$base/analysis/$dir
  grep -Fxq "$token $name" "$p/COMPLETE"
  (cd "$p";test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256)
  cp "$p/summary.json" "$name.json"
  sha256sum "$p/artifacts.sha256" "$name.json" >>parents.sha256
 done
fi
/home/kjhan/miniconda3/bin/python -sB task.py "$mode" >summary.json
sha256sum job.sbatch revision.txt mode.txt parents.sha256 task.py lcdm_g434_trace_density.py summary.json >artifacts.sha256
echo "HARD_CONE_VERIFIED $mode" >COMPLETE
