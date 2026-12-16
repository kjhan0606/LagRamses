#!/bin/bash
#SBATCH --job-name=rar-q-g434-ic-audit
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_g434_ic_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_g434_ic_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=$1
seed_id=$2
[[ "$seed_id" =~ ^[1-9][0-9]*$ ]]
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_g434_ic_replay.sbatch")
lcdm=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
parent=$base/initial_conditions/qumond_g434_zoom_ic_$seed_id
out=$base/initial_conditions/qumond_g434_zoom_ic_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
grep -Fxq 'UNIGRID_SIGNED_FIELDS_VERIFIED' "$parent/UNIGRID_COMPLETE"
grep -Fq "Wrote output file '../ics'" "$parent/zoom/music.log"
(cd "$parent"; sha256sum --status -c inputs.sha256 unigrid.sha256)
(cd "$lcdm"; sha256sum --status -c "$parent/lcdm_reference.sha256" "$parent/lcdm_noise.sha256")
for file in unigrid zoom normalization.json unigrid.json UNIGRID_COMPLETE unigrid.sha256 music_revision.txt; do
    ln -s "$parent/$file" "$file"
done
for file in qumond_g434_zoom_ic qumond_noise_replay qumond_parent_spectra lcdm_g434_music_replay; do
    git -C "$repo" show "$revision:provenance/tools/$file.py" > "$file.py"
done
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 1048576
printf 'Read-only GRAFIC validation for job %s. Input %s. Outputs are manifests and a JSON report under 1 MiB, with %s free bytes. Zero simulation steps, snapshots, backups or new GRAFIC fields.\n' \
    "$seed_id" "$parent/zoom/g434/music.conf" "$free" > output_policy.txt
cat output_policy.txt
sha256sum "$parent"/{inputs.sha256,unigrid.sha256,lcdm_reference.sha256,lcdm_noise.sha256} > generation.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -Bs qumond_g434_zoom_ic.py zoom "$out" --lcdm "$lcdm" > zoom.json
sha256sum --status -c generation.sha256
sha256sum job.sbatch revision.txt output_policy.txt *.py normalization.json unigrid.json UNIGRID_COMPLETE \
    unigrid.sha256 music_revision.txt generation.sha256 zoom.json zoom/music.log zoom/g434/music.conf_log.txt \
    zoom/ics/level_*/ic_* > artifacts.sha256
echo GROUP434_Z99_BARYON_DIAGNOSTIC_IC_VERIFIED > COMPLETE
