#!/bin/bash
#SBATCH --job-name=rar-qlivebulk
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_livebulk_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_livebulk_%j.err
set -euo pipefail
umask 077
module purge
repo=$PWD
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/qumond_fresh_1755163
target=$base/analysis/qumond_livebulk_$SLURM_JOB_ID
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$target"
cmp "$0" <(git show "$1:provenance/tools/qumond_livebulk.sbatch")
cp "$0" "$target/job.sbatch"
cd "$target"
echo "$1" > revision.txt
for tool in qumond_livebulk qumond_liveparts qumond_pad qumond_fresh_edges qumond_peak qumond_remap_fft qumond_remap_source paired_composite; do
    git -C "$repo" show "$1:provenance/tools/$tool.py" > "$tool.py"
done
git -C "$repo" show "$1:provenance/results/qumond_kicks_1755327/tables.sha256" > tables.sha256
echo '7f203f41c9a57a0563369404e7b8b61ddf5c96ba53a9fc44f9d167226c4cc5a3  tables.sha256' | sha256sum -c --status
live=$base/runs/qumond_livepad_1755254
(cd "$parent"
 echo '854bfb539a92a8b857fe00674f634d30bf9523d07abcfdc0ccd2796cfe0de968  results.sha256'|sha256sum -c --status
 sha256sum -c --status results.sha256 inputs.sha256 logs.sha256 "$target/tables.sha256")
(cd "$live"
 echo 'da4e624d50c1e4fa8e4673b284b7fdf02cd7b88aa6f966fd0992528c0a175828  results.sha256'|sha256sum -c --status
 sha256sum -c --status results.sha256 inputs.sha256 l{5,6}/tables.sha256)
sha256sum "$parent/results.sha256" "$live/results.sha256" tables.sha256 > parents.sha256
git -C "$repo" show "$1:provenance/results/qumond_livecheck_1755551/live.json" > baseline.json
echo 'ccd2c37131a01ab1a23d1c87090ab069326f8eb7058dd090a8bf2d21a2302e71  baseline.json' >> parents.sha256
sha256sum -c --status parents.sha256
prior=$base/analysis/qumond_liveparts_1755882
echo 'f68836e93b8a45c0c6f8674878852ba21e21932c10890fc0fcec4af2558a19ee  results.sha256' | (cd "$prior"; sha256sum -c --status; sha256sum -c --status results.sha256)
cp "$prior/vectors.csv" .
grep '  vectors.csv$' "$prior/results.sha256" >> parents.sha256
git -C "$repo" show "$1:provenance/results/qumond_aperture_1755558/aperture.json" > aperture.json
echo 'f3f6b11d5a48b501081094771ba469baaeee0ad0a6ba0c0065d36a3b9e727317  aperture.json' >> parents.sha256
for run in "$parent" "$live/l5" "$live/l6";do
    sha256sum "$run"/seed/{particles_epoch_00006,particle_step_00001,particle_step_00002}.tsv >> parents.sha256
done
sha256sum -c --status parents.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB qumond_livebulk.py "$parent" "$live" > summary.txt
sha256sum -c --status parents.sha256
sha256sum *.py > sources.sha256
sha256sum job.sbatch sources.sha256 parents.sha256 revision.txt summary.txt rms.csv stars.csv > results.sha256
echo PASS > COMPLETE
