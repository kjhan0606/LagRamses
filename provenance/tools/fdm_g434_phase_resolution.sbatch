#!/bin/bash
#SBATCH --job-name=rar-fdm-g434-phase
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_phase_resolution_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_phase_resolution_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?full analysis revision}
parent=$base/initial_conditions/fdm_g434_parent_ic_${2:?parent IC job}
runner=provenance/tools/fdm_g434_phase_resolution.sbatch
cmp "$0" <(git -C "$repo" show "$revision:$runner")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
root=$base/analysis/fdm_g434_phase_resolution_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
printf '%s\n' "$parent" > parent_path.txt
grep -Fxq FDM_GROUP434_COMMON_PHASE_IC_COMPLETE "$parent/COMPLETE"
test ! -e "$parent/FAILED"
grep -E '  ic/ic_(deltac|velc[xyz])$' "$parent/artifacts.sha256" > inputs.sha256
test "$(wc -l < inputs.sha256)" -eq 4
(cd "$parent"; sha256sum -c --status "$root/inputs.sha256")
for name in fdm_g434_phase_resolution qumond_parent_spectra lcdm_g434_music_replay; do
    git -C "$repo" show "$revision:provenance/tools/$name.py" > "$name.py"
done
cp "$0" job.sbatch
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fdm_g434_phase_resolution.py "$parent/ic"
sha256sum revision.txt parent_path.txt inputs.sha256 job.sbatch *.py phase_resolution.json > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo FDM_GROUP434_PHASE_RESOLUTION_MEASURED > COMPLETE
