#!/bin/bash
#SBATCH --job-name=rar-ddo154-disc-width
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_hydrostatic_projection_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_hydrostatic_projection_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
maps=$project/data/littlethings/ddo154
rev=${1:?Pass full source revision}
parent=${2:?Pass successful hydrostatic array}
tool=provenance/tools/ddo154_hydrostatic_projection
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
run=$base/analysis/ddo154_hydrostatic_projection_${SLURM_JOB_ID:?}
mkdir "$run"
cd "$run"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
states=()
for j in 0 1 2; do
    path=$base/analysis/ddo154_hydrostatic_${parent}_$j
    (cd "$path"; grep -Fxq DDO154_HYDROSTATIC_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
    states+=("$path/equilibrium_octant.npz")
done
git -C "$repo" show "$rev:provenance/results/ddo154_aw605_cubes/inputs.sha256" > cubes.sha256
(cd "$maps"; sha256sum --strict --status -c "$run/cubes.sha256")
git -C "$repo" archive "$rev" provenance/tools/{ddo154_hydrostatic_projection,ddo154_cube_noise,ddo154_soliton_cube,ddo154_beam_match,ngc2403_matched_soliton,ngc2403_radial_contrast,rar_ring_projection}.py | tar xf -
sha256sum job.sbatch revision.txt cubes.sha256 provenance/tools/*.py "${states[@]}" > inputs.sha256
env -u LD_LIBRARY_PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -sB "$tool.py" "$maps" "${states[@]}" > report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 report.txt widths.csv > artifacts.sha256
echo DDO154_HYDROSTATIC_PROJECTION_VERIFIED > COMPLETE
