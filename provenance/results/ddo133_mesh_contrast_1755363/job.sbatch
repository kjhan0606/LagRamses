#!/bin/bash
#SBATCH --job-name=rar-d13-gridcap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_mesh_contrast_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_mesh_contrast_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_mesh_contrast.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_mesh_contrast_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static finite halo density reconstruction. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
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
for n in 5;do
    checkdir "$base/ddo133_mass_1753409_$n" DDO133_MASS_COMPLETE e64beb7c31953de121d08bc3b3528dce2856a0fc
done
checkdir "$base/ddo133_hiwalls_1754218" DDO133_HIWALLS_COMPLETE 471d37feb5f3c70fbec99d5a51decc47badbf6d6
checkdir "$base/ddo133_reservoir_1754222" DDO133_RESERVOIR_COMPLETE dab0d33bb783c9181a78d3a43c36359a479302c2
checkdir "$base/ddo133_age_1754249" DDO133_AGE_COMPLETE c827cf35e362eb81c5c2f8d24b0a35cda44a5a85
checkdir "$base/ddo133_pairflow_1754317" DDO133_PAIRFLOW_COMPLETE 7f7cdd35cc1786492d90326335a4f0a82fcc65f4
checkdir "$base/ddo133_remap_1754481" DDO133_REMAP_COMPLETE 1cd9dc0d8bff1a28410ff69e400565753980e132
checkdir "$base/ddo133_viewscore_1754439" DDO133_VIEWSCORE_COMPLETE 6919c4ca64ecc512e4ad126cc2682a77a07dc908
checkdir "$base/ddo133_maprar_1754558" DDO133_MAPRAR_COMPLETE 401fd165950ca8fd4f9f1ce51672461feb0aeafc
checkdir "$base/ddo133_shellflow_1754603" DDO133_SHELLFLOW_COMPLETE d46c5b7393f6fae8f778ea71a74e1b0d68da44f5
checkdir "$base/ddo133_shellbeam_1754629" DDO133_SHELLBEAM_COMPLETE 5e2c7c459fbd70898e938cd9c99fd8e8a2b599c9
checkdir "$base/ddo133_quadrupole_1754656" DDO133_QUADRUPOLE_COMPLETE a9fdf7a6ef8aa5083184a74476541848e869388c
checkdir "$base/ddo133_force_sampling_1754903" DDO133_FORCE_SAMPLING_COMPLETE 1fa6e1c92d4bab029209f4bec4a4121e376e892b
checkdir "$base/ddo133_zone_test_1754941" DDO133_ZONE_TEST_COMPLETE b1088e17df6fe984a4bc86ab401af9e92394da9d
checkdir "$base/ddo133_finite_halo_1754955" DDO133_FINITE_HALO_COMPLETE 4b0ab816446685259d0cfbefffa61e489d1ac314
checkdir "$base/ddo133_contrast_bound_1755289" DDO133_CONTRAST_BOUND_COMPLETE f614b2b0fe4879b3b531decab80921e0007f10d3
checkdir "$base/ddo133_free_contrast_1755298" DDO133_FREE_CONTRAST_COMPLETE cc9fcd72cd039bdb7988d93a3dac04a1a2e95c65
checkdir "$base/ddo133_map_contrast_1755337" DDO133_MAP_CONTRAST_COMPLETE 9c29a2369c3f02f75f5505462d85f493ee2effd0
checkdir "$base/ddo133_gravity_refine_1754134" DDO133_GRAVITY_REFINE_COMPLETE f16ad990c5b669c3315a1067e87a4a60101dd90c
sha256sum provenance/results/ddo133_baryons_1674140/ddo133_maps.json >> parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 --cpus-per-task=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_mesh_contrast.py "$base" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_MESH_CONTRAST_COMPLETE > COMPLETE
