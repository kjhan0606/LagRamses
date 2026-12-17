#!/bin/bash
#SBATCH --job-name=rar-fdm-g434-z86-compare
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_z86_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_z86_compare_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full revision}
hjm=$base/runs/fdm_g434_parent_restart_${2:?HJM target job}
wave=$base/runs/fdm_g434_parent_restart_${3:?wave target job}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_g434_z86_compare.sbatch")
for arm in "$hjm" "$wave"; do
    (cd "$arm"; grep -Fxq FDM_GROUP434_Z86_RESTART_MEASURED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
done
grep -Fxq hjm "$hjm/representation.txt"
grep -Fxq wave "$wave/representation.txt"
root=$base/analysis/fdm_g434_z86_compare_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 268435456
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
cp "$0" job.sbatch
ln -s "$hjm/run.log" run.log
for name in fdm_g434_hjm_parent analyze_qumond_spherical_reference fdm_timestep_convergence; do git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"; done
git -C "$repo" show "$rev:tests/check_fdm_clock.py" > check_fdm_clock.py
printf '%s\n' 'Read-only comparison of the z86 restart snapshots. Reconstruct forces on common L8 mesh and preserve wave resolution metrics. No simulation dumps.' > output_policy.txt
sha256sum job.sbatch revision.txt *.py output_policy.txt "$hjm/artifacts.sha256" "$wave/artifacts.sha256" > inputs.sha256
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 --cpus-per-task=2 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fdm_g434_hjm_parent.py target "$hjm/output_00002/data_00002.h5" "$wave/output_00002/data_00002.h5" 21 > comparison.json
cp "$wave/wave.json" wave_resolution.json
sha256sum -c --status inputs.sha256
sha256sum comparison.json wave_resolution.json inputs.sha256 > artifacts.sha256
echo FDM_GROUP434_Z86_HJM_WAVE_COMPARED > COMPLETE
