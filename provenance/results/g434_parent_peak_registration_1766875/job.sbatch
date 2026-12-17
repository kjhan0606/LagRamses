#!/bin/bash
#SBATCH --job-name=rar-g434-parent-peaks
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_parent_peak_registration_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_parent_peak_registration_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?pinned revision}
parent=$base/runs/g434_qumond_parent_target_${2:?completed target job}
donor=$base/runs/qumond_g434_sources_1764143
script=provenance/tools/g434_parent_peak_registration
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$script.sbatch")
(cd "$parent"; grep -Fxq G434_QUMOND_PARENT_TARGET_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
mask=$donor/ic8/ic_refmap
grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED "$donor/COMPLETE"
printf "%s  %s\n" f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$mask" | sha256sum --strict --status -c -
out=$base/analysis/g434_parent_peak_registration_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{g434_parent_peak_registration,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar xf -
sha256sum job.sbatch revision.txt provenance/tools/*.py tests/*.py "$parent"/{inputs.sha256,artifacts.sha256,summary.json} "$mask" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB "$script.py" \
    "$parent/summary.json" "$parent/ic8/ic_deltab" "$parent/output_00001/data_00001.h5" "$mask" registration.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 registration.json > artifacts.sha256
echo G434_PARENT_PEAK_REGISTRATION_VERIFIED > COMPLETE
