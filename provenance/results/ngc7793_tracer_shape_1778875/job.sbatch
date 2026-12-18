#!/bin/bash
#SBATCH --job-name=rar-7793-tracer
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc7793_tracer_shape_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc7793_tracer_shape_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full RAR commit}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ngc7793_tracer_shape.sbatch")
root=$base/analysis/ngc7793_tracer_shape_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
mkdir revision
git -C "$repo" archive "$revision" provenance/tools/{ngc7793_tracer_shape,ngc7793_outer_holdout,ngc2403_external_halo,ngc2403_cpu512_radial_holdout}.py provenance/results/ngc7793_rotation_provenance_20261202/summary.json | tar -x -C revision
git -C "$repo" show "$revision:provenance/results/ngc7793_photometric_halo_20261203/summary.json" > reference.json
echo 'a6d3c1ae3cdc05c7d69c92722493671641fa647f33880c062bbbb701fcb92717  reference.json' |sha256sum -c -
ln -s "$base/analysis/ngc7793_compiled512_nfw_holdout_1273169" src
(cd src;grep '  compiled_resolution_radii.csv$' result.sha256|sha256sum --strict --status -c -)
echo "$revision" > revision.txt
cp "$0" job.sbatch
sha256sum reference.json revision/provenance/tools/*.py revision/provenance/results/*/summary.json src/{compiled_fields.csv,compiled_resolution_radii.csv,result.sha256} > inputs.sha256
export MPLCONFIGDIR="$root/mpl" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB revision/provenance/tools/ngc7793_tracer_shape.py > report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 scores.csv shared.csv report.txt > artifacts.sha256
echo TRACER_SHAPE_COMPLETE > COMPLETE
