#!/bin/bash
#SBATCH --job-name=rar-d13-frames
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_frames_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_frames_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_frames.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_frames_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo133_mass_design | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
m=${2:?Mass array ID}
w=${3:?Beam weights job ID}
v=${4:?Velocity array ID}
checkdir() {
    local parent="$1" signature="$2" pinned="$3"
    grep -Fxq "$signature" "$parent/COMPLETE"
    grep -Fxq "$pinned" "$parent/revision.txt"
    (cd "$parent"; sha256sum -c --status artifacts.sha256)
    sha256sum "$parent/artifacts.sha256" >> parents.sha256
}
checkdir "$base/ddo133_weights_$w" DDO133_WEIGHTS_COMPLETE 2ada3df0b8ead523bd1f6c5699d3024759f572cf
for i in {0..11}; do
    checkdir "$base/ddo133_mass_${m}_$i" DDO133_MASS_COMPLETE e64beb7c31953de121d08bc3b3528dce2856a0fc
done
for i in {0..3}; do
    checkdir "$base/ddo133_velocity_${v}_$i" DDO133_VELOCITY_COMPLETE 12aed96dd898993e2bcabf50dc67809e4250ff43
done
env -u LD_LIBRARY_PATH "$py" -B provenance/tools/test_ddo133_frames.py
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_frames.py "$base" "$m" "$w" "$v" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_FRAMES_COMPLETE > COMPLETE
