#!/bin/bash
#SBATCH --job-name=rar-g451-split-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_split_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_split_check_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ "$rev" =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_split_check.sbatch)
out=$base/analysis/g451_split_check_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
mkdir -p tools results/g451_z39_1804886
for f in g451_remap_restart.py g451_resume.sbatch zoom_hydro_runtime.sh \
         zoom_resume.py test_zoom_z29_restart.py g451_pair_update.sbatch \
         g451_birth_conditions.py g451_rank_epoch.py g451_writer.py \
         ramses_snapshot_units.py test_g451_split.py; do
    show "provenance/tools/$f" >"tools/$f"
done
for f in check_grafic_zoom_reader.py check_qumond_cosmo_step.py; do show "tests/$f" >"tools/$f"; done
for m in q l; do
    file=results/g451_z39_1804886/${m}_control.nml
    show "provenance/$file" >"$file"
done
for f in tools/*.sbatch; do bash -n "$f"; done
export G451_SOURCE=$repo G451_ARCHIVE=$base/runs
prior=$base/runs/g451_regrid_ElCtgaDb
show provenance/results/g451_regrid_1860437/artifacts.sha256 >benchmark.sha256
cmp benchmark.sha256 "$prior/artifacts.sha256"
(cd "$prior"
 grep -Fxq G451_REGRID_VERIFIED COMPLETE
 sha256sum --status --strict -c artifacts.sha256 staged.sha256
 cd remap; sha256sum --status --strict -c logs.sha256)
native=$base/runs/zoom_q_aout_1804858
(cd "$native"; sha256sum --status --strict -c artifacts.sha256 checkpoints.sha256)
sha256sum tools/* results/*/* job.sbatch revision.txt benchmark.sha256 \
    "$native"/{checkpoints,artifacts}.sha256 "$prior"/remap/logs.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB tools/test_g451_split.py -v >tests.log 2>&1
grep -Fxq OK tests.log
sha256sum --status --strict -c inputs.sha256
sha256sum job.sbatch revision.txt benchmark.sha256 inputs.sha256 tests.log >artifacts.sha256
echo G451_SPLIT_CHECK_VERIFIED >COMPLETE
