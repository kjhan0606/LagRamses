#!/bin/bash
#SBATCH --job-name=rar-qpp-moments
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_moments_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_moments_%j.err
set -Eeuo pipefail
module purge
ulimit -c 0
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_moments.sbatch")
out=$base/analysis/peak_qpp_moments_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
ln -s "$base/initial_conditions/peak_reference_zoom_1781057" control
ln -s "$base/initial_conditions/peak_qpp_zoom_1790373" zoom
test "$(df -B1 --output=avail . | tail -1)" -gt 134217728
for name in peak_reference_zoom_1781057 peak_qpp_zoom_1790373;do
    cmp "$base/initial_conditions/$name/products.sha256" <(git -C "$repo" show "$rev:provenance/results/$name/products.sha256")
    cmp "$base/initial_conditions/$name/summary.json" <(git -C "$repo" show "$rev:provenance/results/$name/summary.json")
done
(cd control;grep -Fxq PAIRED_REFERENCE_L14_VERIFIED COMPLETE; grep "ics/level_008/ic_" products.sha256 | sha256sum --strict --status -c -)
cmp zoom/parent/artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_reference_ic_1781020/artifacts.sha256")
(cd zoom;grep -Fxq PAIRED_QPP_L14_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 products.sha256 artifacts.sha256)
(cd zoom/parent;sha256sum --strict --status -c artifacts.sha256)
cp "$0" job.sbatch
echo "$rev" > revision.txt
for name in peak_qpp_moments peak_aperture_spin qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra ramses_snapshot_units;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:provenance/results/peak_qpp_flux_1790451/summary.json" > reference.json
git -C "$repo" show "$rev:provenance/results/peak_reference_flux_1781070/summary.json" > control.json
sha256sum *.py reference.json control.json control/{summary.json,products.sha256} zoom/{summary.json,products.sha256,artifacts.sha256} zoom/parent/artifacts.sha256 > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
/home/kjhan/miniconda3/bin/python -sB peak_qpp_moments.py > moments.json
/home/kjhan/miniconda3/bin/python -sB peak_aperture_spin.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch moments.json summary.json > artifacts.sha256
echo QPP_MOMENTS_MEASURED > COMPLETE
