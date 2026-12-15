#!/bin/bash
#SBATCH --job-name=rar-d13-nfwrange
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_nfwrange_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_nfwrange_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_nfwrange.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_nfwrange_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Outer NFW continuation and ten-ring speed tolerances. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/lcdm_photometric_l12_inputs_1578517/preparation.json provenance/results/ddo133_support_1754018 provenance/results/ddo133_gradient_1754035 provenance/results/ddo133_domain_1754053 provenance/results/ddo133_tracer_1754110 provenance/results/ddo133_faces_1754164 provenance/results/ddo133_public_inputs provenance/results/ddo133_light_1753075 provenance/results/ddo133_baryons_1674140 | tar -xf -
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
checkdir "$base/ddo133_parent_screen_1755010" DDO133_PARENT_SCREEN_COMPLETE 5b60fed1c282ae620e7b20653985709d2814d2e9
checkdir "$base/ddo133_shellpower_1755737" DDO133_SHELLPOWER_COMPLETE e706927faa31f66bdda2d6a63330904ff9721b93
checkdir "$base/ddo133_anchor_1755767" DDO133_ANCHOR_COMPLETE e2c953aca8c93f1a931933859c52dbbf6a40a88f
checkdir "$base/ddo133_joinmin_1755784" DDO133_JOINMIN_COMPLETE 31493d6e6f46eefd77d50f697ce43e83860b7010
checkdir "$base/ddo133_shiftmass_1755793" DDO133_SHIFTMASS_COMPLETE 6a6faee60ee37583a7e5d0059f52c71bdc2f7fad
for n in {0..11};do
    checkdir "$base/ddo133_mass_1753409_$n" DDO133_MASS_COMPLETE e64beb7c31953de121d08bc3b3528dce2856a0fc
done
checkdir "$base/ddo133_remap_1754481" DDO133_REMAP_COMPLETE 1cd9dc0d8bff1a28410ff69e400565753980e132
checkdir "$base/ddo133_maprar_1754558" DDO133_MAPRAR_COMPLETE 401fd165950ca8fd4f9f1ce51672461feb0aeafc
checkdir "$base/ddo133_gravity_refine_1754134" DDO133_GRAVITY_REFINE_COMPLETE f16ad990c5b669c3315a1067e87a4a60101dd90c
sha256sum provenance/results/ddo133_baryons_1674140/ddo133_maps.json >> parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 --cpus-per-task=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_nfwrange.py "$base" products > products_summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products_summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_NFWRANGE_COMPLETE > COMPLETE
