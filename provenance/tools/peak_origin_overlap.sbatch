#!/bin/bash
#SBATCH --job-name=rar-overlap9
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_origin_overlap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_origin_overlap_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_origin_overlap.sbatch)
out=$base/analysis/peak_origin_overlap_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
mode=$2
echo "$mode overlap. No evolution, snapshots or backups." >policy.txt
echo "$rev" >revision.txt
cp "$0" job.sbatch
show tools/peak_origin_overlap.py >task.py
show tools/lcdm_g205_spatial_refinement_z49.py >lcdm_g205_spatial_refinement_z49.py
sha256sum job.sbatch revision.txt policy.txt *.py >inputs.sha256
case "$mode" in
initial)
 ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_tag9_q_SPVcu8Qf q
 ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_tag9_l_vySTOnAH l
 checks=$base/analysis/peak_tag9_check_1798041
 (cd "$checks"
  grep -Fxq TAG9_CHECK_VERIFIED COMPLETE
  cmp artifacts.sha256 <(show results/peak_tag9_check_1798041/artifacts.sha256)
  sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
 ;;
final)
 ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_origin9_q_oSa72QFt q
 ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_origin9_l_zbRJpFB9 l
 grep -Fxq 1798055 q/jobid.txt
 grep -Fxq 1798056 l/jobid.txt
 for b in q l;do
  (cd "$b"
   grep -Fxq a6b8a5fba754bc72ab410bccee0ed031030ec1b1 revision.txt
   grep -Fxq "Z9_ORIGIN_VERIFIED $b" COMPLETE
   sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
  sha256sum "$b"/{summary.json,logs.sha256,artifacts.sha256} >>inputs.sha256
 done
 [[ $3 =~ ^[0-9]+$ ]]
 prev=$base/analysis/peak_origin_overlap_$3
 (cd "$prev"
  grep -Fxq "Z9_OVERLAP_VERIFIED initial" COMPLETE
  grep -Fxq "$rev" revision.txt
  sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
 cp "$prev/summary.json" initial.json
 sha256sum initial.json >>inputs.sha256
 ;;
*) exit 2;;
esac
for b in l q;do
 (cd "$b";sha256sum --strict --status -c inputs.sha256)
 sha256sum "$b"/ic8/{ic_deltab,ic_pvar_00013} >>inputs.sha256
done
/home/kjhan/miniconda3/bin/python -sB task.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 *.py summary.json >artifacts.sha256
echo "Z9_OVERLAP_VERIFIED $mode" >COMPLETE
