#!/bin/bash
#SBATCH --job-name=rar-d52-cap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=36G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_contrast_bound_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_contrast_bound_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_contrast_bound.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo52_contrast_bound_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static finite halo density reconstruction. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo52_disc_map_20261203 provenance/results/ddo52_stellar_source_20261203/summary.json provenance/results/ddo52_mean_response_1753906/radial.csv provenance/results/ddo133_support_1754018 provenance/results/ddo133_gradient_1754035 provenance/results/ddo133_domain_1754053 provenance/results/ddo133_tracer_1754110 provenance/results/ddo133_faces_1754164 provenance/results/ddo133_public_inputs provenance/results/ddo133_light_1753075 provenance/results/ddo133_baryons_1674140 | tar -xf -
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
checkdir "$base/ddo133_mass_1753409_5" DDO133_MASS_COMPLETE e64beb7c31953de121d08bc3b3528dce2856a0fc
checkdir "$base/ddo133_map_contrast_1755337" DDO133_MAP_CONTRAST_COMPLETE 9c29a2369c3f02f75f5505462d85f493ee2effd0
sha256sum provenance/results/ddo52_disc_map_20261203/{*.gz,sources.json} provenance/results/ddo52_stellar_source_20261203/summary.json provenance/results/ddo52_mean_response_1753906/radial.csv >> parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 --cpus-per-task=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo52_contrast_bound.py "$base" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO52_CONTRAST_BOUND_COMPLETE > COMPLETE
