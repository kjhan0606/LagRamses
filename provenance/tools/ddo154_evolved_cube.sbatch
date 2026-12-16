#!/bin/bash
#SBATCH --job-name=rar-ddo154-evolved-cube
#SBATCH --partition=normal
#SBATCH --array=0-5
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_evolved_cube_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_evolved_cube_%A_%a.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
maps=$project/data/littlethings/ddo154
rev=${1:?Pass full source revision}
tool=provenance/tools/ddo154_evolved_cube
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 268435456
task=${SLURM_ARRAY_TASK_ID:?}
grid=$((task/2))
interpolators=(linear pchip)
method=${interpolators[task%2]}
run=$base/analysis/ddo154_evolved_cube_${SLURM_ARRAY_JOB_ID:?}_$task
mkdir "$run"
trap 'touch "$run/FAILED"' ERR
cd "$run"
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$grid,$method" > case.txt
printf '%s\n' 'Read original H I data, and fixed and evolved force tables. Retain aperture spectra only.' > output_policy.txt
archive=provenance/results/ddo154_matched_soliton_1766631
for name in rings.csv comparison.json; do git -C "$repo" show "$rev:$archive/$name" > "$name"; done
git -C "$repo" show "$rev:$archive/artifacts.sha256" | awk '$2=="rings.csv" || $2=="comparison.json"' > fixed.sha256
test "$(wc -l < fixed.sha256)" = 2
sha256sum -c --status fixed.sha256
if [[ $# == 1 ]]; then
    wave=provenance/results/ddo154_wave_disc_1766768/$grid
    git -C "$repo" show "$rev:$wave/rings.csv" > wave_3d_rings.csv
    git -C "$repo" show "$rev:$wave/artifacts.sha256" > wave_artifacts.sha256
else
    [[ $# == 2 && $2 =~ ^[1-9][0-9]*$ ]]
    wave=$base/analysis/ddo154_wave_disc_${2}_$grid
    (cd "$wave"; grep -Fxq DDO154_WAVE_DISC_VERIFIED COMPLETE
        sha256sum -c --strict --status artifacts.sha256)
    test "$(cat "$wave/revision.txt")" = "$rev"
    test "$(cat "$wave/case.txt")" = "$grid"
    cp "$wave/rings.csv" wave_3d_rings.csv
    cp "$wave/artifacts.sha256" wave_artifacts.sha256
fi
awk '$2=="rings.csv" {print $1"  wave_3d_rings.csv"}' wave_artifacts.sha256 > evolved.sha256
test "$(wc -l < evolved.sha256)" = 1
sha256sum -c --status evolved.sha256
cp "$maps/../iorio2017/ddo154_onlinetab.txt" iorio.txt
echo '203c7398ea8b0eee70d5d8d2855595e543512d5cf14d751f290b1376c73b5853  iorio.txt' | sha256sum -c -
git -C "$repo" show "$rev:provenance/results/ddo154_aw605_cubes/inputs.sha256" > cubes.sha256
(cd "$maps" && sha256sum -c --status "$run/cubes.sha256")
git -C "$repo" archive "$rev" provenance/tools/{ddo154_evolved_cube,ddo154_soliton_cube,ddo154_beam_match,ddo154_cube_noise,ngc2403_matched_soliton,ngc2403_radial_contrast,rar_ring_projection}.py | tar -xf -
sha256sum job.sbatch revision.txt case.txt output_policy.txt *.sha256 *.csv *.json iorio.txt provenance/tools/*.py > inputs.sha256
env -u LD_LIBRARY_PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
    /home/kjhan/miniconda3/bin/python -sB "$tool.py" "$maps" --interpolation "$method"
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 apertures.csv spectra.csv > artifacts.sha256
printf '%s\n' DDO154_EVOLVED_CUBE_COMPLETE > COMPLETE
