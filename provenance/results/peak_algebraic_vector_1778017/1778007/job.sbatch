#!/bin/bash
#SBATCH --job-name=rar-algebraic-vector
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=24G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_algebraic_vector_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_algebraic_vector_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_algebraic_vector_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_algebraic_vector.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
for p in peak_algebraic_vector peak_common_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
 git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
ln -s "$base/runs/peak_dual_series_1776625" q
ln -s "$base/runs/peak_dual_newton_1777551" n
grep -Fxq DUAL_SERIES_VERIFIED q/COMPLETE
grep -Fxq DUAL_NEWTON_VERIFIED n/COMPLETE
for d in q n;do (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256);done
cmp q/ramses_final3d n/ramses_final3d
sed 's/^ use_mond=.true.$/ use_mond=.false./' q/effective.nml | cmp - n/effective.nml
for level in {8..14};do test "$(realpath q/ic$level)" = "$(realpath n/ic$level)";done
sha256sum job.sbatch revision.txt *.py {q,n}/{full.sha256,artifacts.sha256,effective.nml} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_algebraic_vector.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo PEAK_ALGEBRAIC_VECTOR_VERIFIED > COMPLETE
