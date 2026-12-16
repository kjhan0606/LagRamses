#!/bin/bash
#SBATCH --job-name=rar-angst-velocity-beam
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/angst_beam_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/angst_beam_%j.err
set -euo pipefail
umask 077
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?source revision}
plane_job=${2:?force planes job}
[[ "$plane_job" =~ ^[0-9]+$ ]]
source=provenance/tools/angst_beam.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$source")
analysis=/gpfs/kjhan/RAR_QUMOND/analysis
plane=$analysis/angst_plane_$plane_job
(cd "$plane"; grep -Fxq ANGST_PLANE_COMPLETE COMPLETE; sha256sum --strict --status -c artifacts.sha256)
out=$analysis/angst_beam_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
base=provenance/results
meta=$base/vla_angst_metadata
light=$base/vla_angst_light_1763831
hi=$base/angst_hi0_1763900
support=$base/angst_support_1763907
git -C "$repo" archive "$rev" provenance/tools/{angst_beam,vla_angst_metadata,ngc2403_external_halo,ngc2403_cpu512_radial_holdout}.py \
    "$meta"/{screen,s4g_geometry}.csv "$light"/{beams.csv,artifacts.sha256} \
    "$hi"/{calibration.csv,maps.csv,artifacts.sha256} "$support"/{pairs.csv,artifacts.sha256} | tar -xf -
for p in "$light" "$hi" "$support"; do (cd "$p"; sha256sum -c --ignore-missing artifacts.sha256); done
sha256sum "$plane/artifacts.sha256" provenance/tools/*.py "$meta"/*.csv "$light/beams.csv" \
    "$hi"/{calibration,maps}.csv "$support/pairs.csv" > parents.sha256
export OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -EsB provenance/tools/angst_beam.py \
    "$meta" "$root/data/vla_angst/hi_moment0_20261216" \
    "$hi/calibration.csv" "$support/pairs.csv" "$light/beams.csv" "$hi/maps.csv" "$plane"
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 beam.csv > artifacts.sha256
echo ANGST_VELOCITY_BEAM_COMPLETE > COMPLETE
