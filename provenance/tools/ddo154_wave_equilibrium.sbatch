#!/bin/bash
#SBATCH --job-name=rar-ddo154-wave-core
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_wave_equilibrium_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_wave_equilibrium_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass full source revision}
tool=provenance/tools/ddo154_wave_equilibrium
options=()
products=(wave_report.json wave_rings.csv)
if [[ ${2:-} == compensated ]]; then
    options+=(--compensated)
    products+=(wave_seed.csv)
else
    test "$#" -eq 1
fi
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 268435456
run=$base/analysis/ddo154_wave_equilibrium_${SLURM_JOB_ID:?}
mkdir "$run"
trap 'touch "$run/FAILED"' ERR
cd "$run"
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "${options[@]}" > options.txt
printf '%s\n' 'Spherical reference only. Store scalar diagnostics and sampled speeds, no snapshots or backups.' > output_policy.txt
archive=provenance/results/ddo154_matched_soliton_1766631
for name in comparison.json rings.csv; do git -C "$repo" show "$rev:$archive/$name" > "$name"; done
git -C "$repo" show "$rev:$archive/artifacts.sha256" | awk '$2=="rings.csv" || $2=="comparison.json"' > forcing.sha256
test "$(wc -l < forcing.sha256)" = 2
sha256sum -c --status forcing.sha256
sources=provenance/results/ddo154_fixed_source_inputs_20261202
for name in source_contract.json star_profile_code.dat hi_profile_code.dat; do
    git -C "$repo" show "$rev:$sources/$name" > "$name"
done
git -C "$repo" archive "$rev" provenance/tools/{ddo154_wave_equilibrium,ngc2403_matched_soliton,ngc2403_radial_contrast,rar_ring_projection}.py | tar -xf -
sha256sum job.sbatch revision.txt options.txt output_policy.txt forcing.sha256 *.dat *.json rings.csv provenance/tools/*.py > inputs.sha256
env -u LD_LIBRARY_PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -sB "$tool.py" "${options[@]}"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 "${products[@]}" > artifacts.sha256
printf '%s\n' DDO154_WAVE_EQUILIBRIUM_VERIFIED > COMPLETE
