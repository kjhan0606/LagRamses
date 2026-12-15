#!/bin/bash
#SBATCH --job-name=rar-d13-profile
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_wall_profiles_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_wall_profiles_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_wall_profiles.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_wall_profiles_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Isothermal annulus, 120 Myr, prescribed gravity. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo133_support_1754018 provenance/results/ddo133_gradient_1754035 provenance/results/ddo133_domain_1754053 provenance/results/ddo133_tracer_1754110 | tar -xf -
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
for n in 5;do
    checkdir "$base/ddo133_mass_1753409_$n" DDO133_MASS_COMPLETE e64beb7c31953de121d08bc3b3528dce2856a0fc
done
checkdir "$base/ddo133_faces_1754164" DDO133_FACES_COMPLETE 155388baf93237803dbec10967cd20f7542b891c
checkdir "$base/ddo133_hiwalls_1754207" DDO133_HIWALLS_COMPLETE 8f057a38a716eb6b2d18b0b3b6051fc1fca3e977
sha256sum provenance/results/ddo133_tracer_1754110/products/rings.csv provenance/results/ddo133_support_1754018/products/selected.csv provenance/results/ddo133_gradient_1754035/products/*.csv provenance/results/ddo133_domain_1754053/products/diagnostics.csv >> parents.sha256
sha256sum -c --status parents.sha256
mkdir products
for width in 11 16.5;do
    srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_walls.py "$base" "products/$width" "$width"
done
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/*/*.csv > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_WALL_PROFILES_COMPLETE > COMPLETE
