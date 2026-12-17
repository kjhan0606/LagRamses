#!/bin/bash
#SBATCH --job-name=rar-ddo154-hydrostatic
#SBATCH --partition=normal
#SBATCH --array=0-2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_hydrostatic_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_hydrostatic_%A_%a.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass full source revision}
tool=provenance/tools/ddo154_hydrostatic_disc
grid=${2:-1}
[[ "$grid" =~ ^[123]$ ]]
halo_args=()
if [[ "${3:-}" == periodic ]]; then halo_args=(--periodic-halo); fi
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 268435456
run=$base/analysis/ddo154_hydrostatic_${SLURM_ARRAY_JOB_ID:?}_${SLURM_ARRAY_TASK_ID:?}
mkdir "$run"
trap 'touch "$run/FAILED"' ERR
cd "$run"
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$SLURM_ARRAY_TASK_ID" > case.txt
printf '%s\n' "Coupled vertical equilibrium of observed gas columns, grid $grid, halo arguments: ${halo_args[*]}. Octant IC only for grid 1 (64 MiB cap). No simulation snapshots or backups." > output_policy.txt
wave=provenance/results/ddo154_wave_equilibrium_1766757
for name in wave_report.json wave_rings.csv wave_seed.csv; do git -C "$repo" show "$rev:$wave/$name" > "$name"; done
git -C "$repo" show "$rev:$wave/artifacts.sha256" | awk '$2=="wave_report.json" || $2=="wave_rings.csv" || $2=="wave_seed.csv"' > seed.sha256
test "$(wc -l < seed.sha256)" = 3
sha256sum -c --status seed.sha256
mv wave_rings.csv radial_wave_rings.csv
archive=provenance/results/ddo154_matched_soliton_1766631
git -C "$repo" show "$rev:$archive/comparison.json" > comparison.json
sources=provenance/results/ddo154_fixed_source_inputs_20261202
for name in source_contract.json star_profile_code.dat hi_profile_code.dat; do
    git -C "$repo" show "$rev:$sources/$name" > "$name"
done
cp /home/kjhan/BackUP/rar/data/littlethings/iorio2017/ddo154_onlinetab.txt iorio.txt
echo '203c7398ea8b0eee70d5d8d2855595e543512d5cf14d751f290b1376c73b5853  iorio.txt' | sha256sum -c -
git -C "$repo" archive "$rev" provenance/tools/{ddo154_hydrostatic_disc,ddo154_wave_relax,ddo154_wave_disc,ddo154_wave_equilibrium,ngc2403_fr02_periodic_boxes,ngc2403_matched_soliton,ngc2403_radial_contrast,rar_ring_projection}.py | tar -xf -
sha256sum job.sbatch revision.txt case.txt output_policy.txt seed.sha256 iorio.txt *.dat *.json *.csv provenance/tools/*.py > inputs.sha256
env -u LD_LIBRARY_PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -sB "$tool.py" "$SLURM_ARRAY_TASK_ID" --workers "$SLURM_CPUS_PER_TASK" --grid "$grid" "${halo_args[@]}"
sha256sum --strict --status -c inputs.sha256
if [[ "$grid" == 1 ]]; then
    test "$(stat -c %s equilibrium_octant.npz)" -lt 67108864
    payload=(equilibrium_octant.npz)
else
    test ! -e equilibrium_octant.npz
    payload=()
fi
if [[ "${#halo_args[@]}" -gt 0 ]]; then payload+=(halo_density_code.dat); fi
sha256sum inputs.sha256 equilibrium.json rings.csv "${payload[@]}" > artifacts.sha256
printf '%s\n' DDO154_HYDROSTATIC_VERIFIED > COMPLETE
