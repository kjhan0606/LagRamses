#!/bin/bash
#SBATCH --job-name=rar-ddo154-soliton-cube
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_soliton_cube_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_soliton_cube_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
maps=$project/data/littlethings/ddo154
rev=${1:?Pass full source revision}
order=${2:-12}
tool=provenance/tools/ddo154_soliton_cube
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 268435456
run=$base/analysis/ddo154_soliton_cube_${SLURM_JOB_ID:?}
mkdir "$run"
trap 'touch "$run/FAILED"' ERR
cd "$run"
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$order" > quadrature_order.txt
printf '%s\n' 'Observed cube read-only. Retain spectra and summary; no synthetic datacubes or snapshots.' > output_policy.txt
archive=provenance/results/ddo154_matched_soliton_1766631
for filename in rings.csv comparison.json; do
    git -C "$repo" show "$rev:$archive/$filename" > "$filename"
done
git -C "$repo" show "$rev:$archive/artifacts.sha256" | awk '$2=="rings.csv" || $2=="comparison.json"' > force.sha256
test "$(wc -l < force.sha256)" = 2
sha256sum -c force.sha256
cp "$maps/../iorio2017/ddo154_onlinetab.txt" iorio.txt
echo '203c7398ea8b0eee70d5d8d2855595e543512d5cf14d751f290b1376c73b5853  iorio.txt' | sha256sum -c -
git -C "$repo" show "$rev:provenance/results/ddo154_aw605_cubes/inputs.sha256" > cubes.sha256
(cd "$maps" && sha256sum -c --status "$run/cubes.sha256")
git -C "$repo" archive "$rev" provenance/tools/{ddo154_soliton_cube,ddo154_beam_match,ddo154_cube_noise,ngc2403_matched_soliton,ngc2403_radial_contrast,rar_ring_projection}.py | tar -xf -
sha256sum job.sbatch revision.txt quadrature_order.txt output_policy.txt *.sha256 *.csv *.json iorio.txt provenance/tools/*.py > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py" "$maps" --order "$order"
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 apertures.csv spectra.csv > artifacts.sha256
printf '%s\n' DDO154_SOLITON_CUBE_COMPLETE > COMPLETE
