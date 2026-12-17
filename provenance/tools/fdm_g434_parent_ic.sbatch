#!/bin/bash
#SBATCH --job-name=rar-fdm-g434-z99
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_parent_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_parent_ic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ref=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
camb=$base/analysis/fdm_transfers_1764263
rev=${1:?full analysis revision}
runner=provenance/tools/fdm_g434_parent_ic.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/initial_conditions/fdm_g434_parent_ic_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
printf 'Group 434 FDM z99 transfer and initial conditions only. No RAMSES steps, snapshots, or backups. GRAFIC 12 fields, under 1 GiB, 2 GiB free-space gate. Available bytes %s.\n' "$free" > output_policy.txt
cp "$0" job.sbatch
test ! -e "$ref/FAILED"
grep -Fxq Z99_GROUP434_IC_AND_RAW_FIELD_COMPARISON_COMPLETE "$ref/COMPLETE"
awk '$2 ~ /^g434\/music.conf(_log.txt)?$/ || $2 ~ /^200\/(settings.json|transfer_z99.dat)$/ {print}' "$ref/artifacts.sha256" > reference.sha256
grep '  g434/wnoise_0008.bin$' "$ref/reference_noise.sha256" >> reference.sha256
test "$(wc -l < reference.sha256)" -eq 5
(cd "$ref"; sha256sum -c --status "$root/reference.sha256")
test ! -e "$camb/FAILED"
grep -Fxq FDM_TRANSFER_TESTS_COMPLETE "$camb/COMPLETE"
grep -Fxq 'lagCAMB ae654008bbd09a6c15c4218eb3f178e57008d980' "$camb/revisions.txt"
cp "$camb/revisions.txt" camb_revisions.txt
(cd "$camb"; grep '  camb/camblib.so$' artifacts.sha256 | sha256sum -c --status)
for name in fdm_g434_parent_ic qumond_g434_zoom_ic qumond_noise_replay qumond_parent_spectra lcdm_g434_music_replay paired_parent_ic lcdm_parent_source paired_parent_cic; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$camb"
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fdm_g434_parent_ic.py "$ref"
sha256sum revision.txt output_policy.txt job.sbatch reference.sha256 camb_revisions.txt *.py transfer_{coarse,fine}.npy transfer_comparison.json initial_conditions.json ic/ic_* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo FDM_GROUP434_COMMON_PHASE_IC_COMPLETE > COMPLETE
