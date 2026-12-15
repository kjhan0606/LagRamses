#!/bin/bash
#SBATCH --job-name=rar-seed-volume
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_seed_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_seed_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
reader=$base/analysis/qumond_parent_spectra_1757442
archive=$base/initial_conditions/qumond_lcdm_grafic_z49_n256_1260246
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_seed_volume.sbatch")
verify() (
    cd "$reader"
    grep -Fxq PAIRED_READER_VERIFIED READER_COMPLETE
    grep -Fxq PARENT_SPECTRA_COMPLETE COMPLETE
    echo '02d98f0ec223db1a80dcf2d6b2e86fa0294b5fdbc7572b92cca052ec89e1d319  artifacts.sha256' | sha256sum -c --status
    sha256sum --quiet -c artifacts.sha256 paired_inputs.sha256 archive.sha256 cdm.sha256
)
verify
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 134217728
root=$base/analysis/seed_volume_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Spectral force analysis, no GRAFIC output, backups or snapshots. Free bytes $free" > output_policy.txt
cp "$reader"/{qumond_noise_replay,qumond_parent_spectra,lcdm_g434_music_replay,lcdm_parent_source}.py .
for name in paired_seed_force test_paired_seed_force paired_seed_volume;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:tests/qumond_parent_force.py" > qumond_parent_force.py
sha256sum "$reader"/{artifacts.sha256,normalization.json,linear_source.json} > parent.sha256
sha256sum job.sbatch revision.txt output_policy.txt *.py parent.sha256 > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
run=(srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -EB)
"${run[@]}" test_paired_seed_force.py -v > regression.log 2>&1
"${run[@]}" paired_seed_volume.py "$archive" "$reader" > field.json
verify
sha256sum --quiet -c parent.sha256 inputs.sha256
sha256sum inputs.sha256 regression.log field.json draws.json > artifacts.sha256
echo GAUSSIAN_SEED_VOLUME_ONLY > COMPLETE
