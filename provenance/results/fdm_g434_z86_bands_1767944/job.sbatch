#!/bin/bash
#SBATCH --job-name=rar-fdm-g434-z86-bands
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_z86_bands_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_z86_bands_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full revision}
hjm=$base/runs/fdm_g434_parent_restart_1767742
wave=$base/runs/fdm_g434_parent_restart_1767746
comparison=$base/analysis/fdm_g434_z86_compare_1767748
script=provenance/tools/fdm_g434_z86_bands
cmp "$0" <(git -C "$repo" show "$rev:$script.sbatch")
for arm in "$hjm" "$wave"; do
    (cd "$arm"; grep -Fxq FDM_GROUP434_Z86_RESTART_MEASURED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
done
(cd "$comparison"; grep -Fxq FDM_GROUP434_Z86_HJM_WAVE_COMPARED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
root=$base/analysis/fdm_g434_z86_bands_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 268435456
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
cp "$0" job.sbatch
for name in fdm_g434_z86_bands fdm_g434_hjm_parent analyze_qumond_spherical_reference fdm_timestep_convergence; do git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"; done
git -C "$repo" show "$rev:tests/check_fdm_clock.py" > check_fdm_clock.py
printf '%s\n' 'Read-only shell decomposition of the measured common L8 force residual; no simulation or new snapshots.' > output_policy.txt
sha256sum job.sbatch revision.txt *.py output_policy.txt "$hjm/artifacts.sha256" "$wave/artifacts.sha256" "$comparison/artifacts.sha256" > inputs.sha256
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 --cpus-per-task=2 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fdm_g434_z86_bands.py "$hjm/output_00002/data_00002.h5" "$wave/output_00002/data_00002.h5" "$comparison/comparison.json" > bands.json
sha256sum -c --status inputs.sha256
sha256sum bands.json inputs.sha256 > artifacts.sha256
echo FDM_GROUP434_Z86_FORCE_BANDS_MEASURED > COMPLETE
