#!/bin/bash
#SBATCH --job-name=rar-tag-freeze
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/tag_freeze_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/tag_freeze_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/tag_freeze_$SLURM_JOB_ID
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/tag_freeze.sbatch)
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
show results/tag_align_1801338/summary.json >alignment.json
for b in q l; do
    (cd "$b"; grep -F '  output_00001/data_00001.h5' logs.sha256 >"$out/$b-snapshot.sha256"
     test "$(wc -l <"$out/$b-snapshot.sha256")" -eq 1
     sha256sum --strict --status -c "$out/$b-snapshot.sha256")
done
show tools/tag_regions.py >region_analysis.py
show results/tag_regions_1801344/regions.csv >expected.csv
show tools/tag_freeze.py >measure.py
show tools/lcdm_g434_trace_density.py >lcdm_g434_trace_density.py
/home/kjhan/miniconda3/bin/python -sB measure.py
sha256sum job.sbatch revision.txt parents.sha256 prior.json measure.py lcdm_g205_spatial_refinement_z49.py alignment.json ?-snapshot.sha256 region_analysis.py expected.csv lcdm_g434_trace_density.py budget.csv endpoints.npz >artifacts.sha256
echo TAG_FOOTPRINTS_FROZEN >COMPLETE
