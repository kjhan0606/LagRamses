#!/bin/bash
#SBATCH --job-name=rar-d13-pixel
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:09:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_pixelnoise_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_pixelnoise_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_pixelnoise.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_pixelnoise_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo133_joint_modes_1753940 provenance/results/ddo133_public_inputs provenance/results/ddo133_light_1753075 provenance/results/ddo133_baryons_1674140 | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
checkdir() {
    local parent="$1" signature="$2" pinned="$3"
    grep -Fxq "$signature" "$parent/COMPLETE"
    grep -Fxq "$pinned" "$parent/revision.txt"
    (cd "$parent"; sha256sum -c --status artifacts.sha256)
    sha256sum "$parent/artifacts.sha256" >> parents.sha256
}
for n in {0..11};do
    checkdir "$base/ddo133_mass_1753409_$n" DDO133_MASS_COMPLETE e64beb7c31953de121d08bc3b3528dce2856a0fc
done
sha256sum provenance/results/ddo133_joint_modes_1753940/products/*.npz >> parents.sha256
src=$base/ddo133_mode_forecast_1753959
checkdir "$src" COMPLETE 382118d7aff0b121eb149c5a1e2b478a056f2a52
cp "$src"/products/{forecast.csv,modes.npz} .
sha256sum forecast.csv modes.npz >> parents.sha256
data=/home/kjhan/BackUP/rar/data/littlethings/ddo133
pub=provenance/results/ddo133_public_inputs
sed -n "2s|  |  $data/|p" "$pub/maps.sha256" >> parents.sha256
sha256sum provenance/results/ddo133_baryons_1674140/ddo133_maps.json provenance/results/ddo133_light_1753075/products/geometry.json >> parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_oval.py "$base" --pixel-correlation "$data" > analysis.log
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 analysis.log products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo COMPLETE > COMPLETE
