#!/bin/bash
#SBATCH --job-name=rar-1672-tiltcompare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_inclined_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_inclined_compare_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc1672_inclined_compare.sbatch")
out=$base/ngc1672_inclined_compare_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
for pair in baseline:1777303 plus:1777637 minus:1777638; do
  mode=${pair%:*}; id=${pair#*:}
  if [[ $mode == baseline ]];then src=$base/ngc1672_outer_gas_$id; flag=NGC1672_OUTER_GAS_VERIFIED;else src=$base/ngc1672_inclined_field_$id; flag=NGC1672_INCLINED_FIELD_VERIFIED;fi
  (cd "$src";grep -Fxq "$flag" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
  mkdir "$mode"
  if [[ $mode == baseline ]];then cp "$src/forces_768_192.csv" "$mode/";else cp "$src/forces.csv" "$mode/";fi
  cp "$src/artifacts.sha256" "$mode/"
  echo "$src" >> sources.txt
done
git -C "$repo" show "$rev:provenance/tools/ngc1672_inclined_compare.py" > compare.py
sha256sum job.sbatch revision.txt sources.txt compare.py */* > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB compare.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt sources.txt compare.py inputs.sha256 summary.json > artifacts.sha256
echo NGC1672_INCLINED_COMPARE_VERIFIED > COMPLETE
