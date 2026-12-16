#!/bin/bash
#SBATCH --job-name=rar-vreplay
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_vreplay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_vreplay_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
dir=provenance/results/rar_vwindow_1762117
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_vreplay.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 268435456
out=$base/analysis/rar_vreplay_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" -- "$dir" |tar xf -
(cd "$dir";sha256sum --status -c archive.sha256)
bash "$dir/rebuild.sh" "$out/replay" |tee report.txt
grep -qx VERIFIED replay/COMPLETE
(cd "$dir";sha256sum --status -c archive.sha256)
for f in "$dir"/{vscan/selected,isoquad/controls,isoquad/isolated,vscale/variation,vscale/margins,vprecision/precision,vwindow/windows,vwindow/bounds,vcheck/check}.csv; do
   name=$(basename "$f")
   if cmp -s "$f" "replay/$name";then echo "$name identical";else echo "$name within tolerance";fi
done |tee match.txt
sha256sum revision.txt job.sbatch report.txt replay/COMPLETE match.txt > artifacts.sha256
echo RAR_ANNULI_REPRODUCED > COMPLETE
