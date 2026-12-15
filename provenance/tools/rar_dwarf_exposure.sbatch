#!/bin/bash
#SBATCH --job-name=rar-dwarf-edge
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_exposure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_exposure_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_dwarf_exposure.sbatch")
root=$base/analysis/dwarf_exposure_${SLURM_JOB_ID:?}
src=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
test -f "$src/COMPLETE"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir products
echo "$rev" > revision.txt
cp "$0" job.sbatch
echo "Read masks and parent particle positions, no IC grids, snapshots or backups. free_bytes=$free" > output_policy.txt
awk -v dir="$src/" '$2=="music.log" || $2=="g434/points.txt" || $2 ~ /^ics\/level_0(08|09|10|11|12)\/ic_refmap$/ {print $1 "  " dir $2}' "$src/artifacts.sha256" > parents.sha256
test "$(wc -l < parents.sha256)" -eq 7
ref=provenance/results/lcdm_photometric_zoom_1578501
git -C "$repo" archive "$rev" "$ref" provenance/results/dwarf_margin_1755184/products/margin.json | tar -xf -
cp provenance/results/dwarf_margin_1755184/products/margin.json prior.json
(cd "$ref"; sha256sum -c --status results.sha256)
grep -E "data_00003.h5$|cell_xyz_by_id.npy$" "$ref/parent_inputs.sha256" >> parents.sha256
test "$(wc -l < parents.sha256)" -eq 9
sha256sum -c --status parents.sha256
git -C "$repo" archive "$rev" provenance/tools/{rar_dwarf_exposure,lcdm_g434_trace_density}.py | tar -xf -
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_dwarf_exposure.py "$base" "$ref" "$src" > products/exposure.json
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch output_policy.txt parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DWARF_EXPOSURE_COMPLETE > COMPLETE
