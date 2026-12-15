#!/bin/bash
#SBATCH --job-name=rar-d13-remap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=90G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_remap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_remap_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_remap.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_remap_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static fields at nine orientations. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo133_support_1754018 provenance/results/ddo133_gradient_1754035 provenance/results/ddo133_domain_1754053 provenance/results/ddo133_tracer_1754110 provenance/results/ddo133_faces_1754164 provenance/results/ddo133_public_inputs provenance/results/ddo133_light_1753075 provenance/results/ddo133_baryons_1674140 provenance/results/ddo133_light_inputs provenance/results/ddo133_maps_1753106 | tar -xf -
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
data=/home/kjhan/BackUP/rar/data/littlethings/ddo133
light=provenance/results/ddo133_light_inputs
cmp "$light/catalog_sky.csv" "$data/s4g/catalog_sky.csv"
cat provenance/results/ddo133_public_inputs/s4g.sha256 "$light/catalogue.sha256" | sed "s|  |  $data/s4g/|" >> parents.sha256
sha256sum provenance/results/ddo133_maps_1753106/products/p3_20.npz provenance/results/ddo133_baryons_1674140/ddo133_stellar_annuli.csv >> parents.sha256
sed -n "2s|  |  $data/|p" provenance/results/ddo133_public_inputs/maps.sha256 >> parents.sha256
sha256sum provenance/results/ddo133_faces_1754164/products/rings.csv provenance/results/ddo133_light_1753075/products/geometry.json provenance/results/ddo133_baryons_1674140/ddo133_maps.json provenance/results/ddo133_tracer_1754110/products/rings.csv provenance/results/ddo133_support_1754018/products/selected.csv provenance/results/ddo133_gradient_1754035/products/*.csv provenance/results/ddo133_domain_1754053/products/diagnostics.csv >> parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 --cpus-per-task=3 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_remap.py "$base" "$data" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_REMAP_COMPLETE > COMPLETE
