#!/bin/bash
#SBATCH --job-name=rar-fdm-g434-l9-ic
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_parent_resample_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_parent_resample_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full analysis revision}
parent=$base/initial_conditions/fdm_g434_parent_ic_${2:?IC job}
check=$base/analysis/fdm_g434_phase_resolution_${3:?phase diagnosis job}
runner=provenance/tools/fdm_g434_parent_resample.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 6442450944
root=$base/initial_conditions/fdm_g434_parent_resample_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$parent" > parent_path.txt
printf 'L8 Fourier support sampled on L9 gas and wave grid. Eight GRAFIC fields, 4 GiB plus headers, free-space gate 6 GiB, available bytes %s. No new noise, particles, simulation steps, snapshots or backups.\n' "$free" > output_policy.txt
grep -Fxq FDM_GROUP434_COMMON_PHASE_IC_COMPLETE "$parent/COMPLETE"
grep -Fxq FDM_GROUP434_PHASE_RESOLUTION_MEASURED "$check/COMPLETE"
grep -Fxq "$parent" "$check/parent_path.txt"
(cd "$check"; sha256sum --status -c artifacts.sha256)
cp "$check/phase_resolution.json" .
grep -E '  ic/ic_(delta[bc]|vel[bc][xyz])$' "$parent/artifacts.sha256" > reference.sha256
test "$(wc -l < reference.sha256)" -eq 8
(cd "$parent"; sha256sum -c --status "$root/reference.sha256")
for name in fdm_g434_parent_resample fdm_g434_phase_resolution paired_parent_ic lcdm_parent_source paired_parent_cic qumond_noise_replay qumond_parent_spectra lcdm_g434_music_replay; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
cp "$0" job.sbatch
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fdm_g434_parent_resample.py "$parent/ic" phase_resolution.json
sha256sum revision.txt parent_path.txt output_policy.txt reference.sha256 phase_resolution.json job.sbatch *.py resampling.json ic/ic_* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo FDM_GROUP434_L9_IC_COMPLETE > COMPLETE
