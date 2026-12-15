#!/bin/bash
#SBATCH --job-name=rar-d13-flownoise
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_flownoise_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_flownoise_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_flownoise.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_flownoise_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Isothermal annulus, 120 Myr, prescribed gravity. 24 velocity tracks with 144 off-source noise placements at each of three epochs, fixed tracer profile. No galaxy velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo133_support_1754018 provenance/results/ddo133_gradient_1754035 provenance/results/ddo133_domain_1754053 provenance/results/ddo133_tracer_1754110 provenance/results/ddo133_faces_1754164 provenance/results/ddo133_public_inputs provenance/results/ddo133_light_1753075 provenance/results/ddo133_baryons_1674140 | tar -xf -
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
for n in 5 7;do
    checkdir "$base/ddo133_mass_1753409_$n" DDO133_MASS_COMPLETE e64beb7c31953de121d08bc3b3528dce2856a0fc
done
checkdir "$base/ddo133_hiwalls_1754218" DDO133_HIWALLS_COMPLETE 471d37feb5f3c70fbec99d5a51decc47badbf6d6
checkdir "$base/ddo133_reservoir_1754222" DDO133_RESERVOIR_COMPLETE dab0d33bb783c9181a78d3a43c36359a479302c2
checkdir "$base/ddo133_age_1754249" DDO133_AGE_COMPLETE c827cf35e362eb81c5c2f8d24b0a35cda44a5a85
checkdir "$base/ddo133_timescan_1754315" DDO133_TIMESCAN_COMPLETE 6b962f47afc5fdf97a45e394324fc48f3ef1f23c
checkdir "$base/ddo133_parity_1754407" DDO133_PARITY_COMPLETE 3b12356642f4aa9031627ae2762c5a545929a1f3
checkdir "$base/ddo133_morphcheck_1754437" DDO133_MORPHCHECK_COMPLETE d91af77101edd74fcd048a9ade9de02a29d30696
checkdir "$base/ddo133_morphlong_1754458" DDO133_MORPHLONG_COMPLETE 8eca680aa917c31255555217a7aa5862cda25a41
checkdir "$base/ddo133_remap_1754481" DDO133_REMAP_COMPLETE 1cd9dc0d8bff1a28410ff69e400565753980e132
checkdir "$base/ddo133_shellbound_1754588" DDO133_SHELLBOUND_COMPLETE 1241cb71e67fe5e5b52f27cf9baf323374fa6ade
checkdir "$base/ddo133_shellflow_1754603" DDO133_SHELLFLOW_COMPLETE d46c5b7393f6fae8f778ea71a74e1b0d68da44f5
checkdir "$base/ddo133_shellnoise_1754630" DDO133_SHELLNOISE_COMPLETE a381a68a57d3ca06b67fd491a5b8ab4121ee13f3
checkdir "$base/ddo133_shellcenter_1754644" DDO133_SHELLCENTER_COMPLETE d91b1cf68e93b1d73273af21d74f9d3ce4af7939
checkdir "$base/ddo133_quadrupole_1754656" DDO133_QUADRUPOLE_COMPLETE a9fdf7a6ef8aa5083184a74476541848e869388c
checkdir "$base/ddo133_beamforce_1757387" DDO133_BEAMFORCE_COMPLETE 200849b98dc9aa4f2c84e0b88847eb027c40d6aa
checkdir "$base/ddo133_beamgap_1757396" DDO133_BEAMGAP_COMPLETE 48396c255c256cfe8aeb2117486c140f060ada21
checkdir "$base/ddo133_quadnoise_1754679" DDO133_QUADNOISE_COMPLETE c290426691054c441f215c13a4d406ad4fced4b2
checkdir "$base/ddo133_beamflow_1757419" DDO133_BEAMFLOW_COMPLETE 556f702251ef9dcf2ca02d58de501a32c5eb73d9
data=/home/kjhan/BackUP/rar/data/littlethings/ddo133
sed -n "1,2s|  |  $data/|p" provenance/results/ddo133_public_inputs/maps.sha256 >> parents.sha256
sha256sum provenance/results/ddo133_faces_1754164/products/rings.csv provenance/results/ddo133_light_1753075/products/geometry.json provenance/results/ddo133_baryons_1674140/ddo133_maps.json provenance/results/ddo133_tracer_1754110/products/rings.csv provenance/results/ddo133_support_1754018/products/selected.csv provenance/results/ddo133_gradient_1754035/products/*.csv provenance/results/ddo133_domain_1754053/products/diagnostics.csv >> parents.sha256
sha256sum -c --status parents.sha256
cp provenance/results/ddo133_light_1753075/products/geometry.json .
for file in ddo133_velocity_1753559/1/products/speeds.npz ddo133_mode_forecast_1753959/products/modes.npz;do
    git -C "$repo" show "$rev:provenance/results/$file" > "${file##*/}"
done
cp provenance/tools/ddo133_cubes.sha256 .
sha256sum geometry.json speeds.npz modes.npz ddo133_cubes.sha256 >> parents.sha256
(cd "$data";sha256sum -c --status "$root/ddo133_cubes.sha256")
srun --ntasks=1 --cpus-per-task=4 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_flownoise.py "$data" "$base" products
(cd "$data";sha256sum -c --status "$root/ddo133_cubes.sha256")
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_FLOWNOISE_COMPLETE > COMPLETE
