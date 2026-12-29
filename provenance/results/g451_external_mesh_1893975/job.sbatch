#!/bin/bash
#SBATCH --job-name=rar-g451-emesh
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_external_mesh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_external_mesh_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_external_mesh.sbatch)
out=$base/analysis/g451_external_mesh_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Fixed physical offsets and aperture samples from 1893929, eight 128-cubed grids and independent spectral differentiation. No evolution or dumps." >policy.txt
for f in g451_external_mesh peak_external_field lcdm_g434_music_replay g451_mode_forces g451_expansion g451_birth_conditions peak_uniform_force \
    ramses_snapshot_units lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density zoom_paired_ages; do
    show "tools/$f.py" >"$f.py"
done
stage(){
    local parent=$1 name=$2 dest=${3:-$2}
    show "results/$parent/$name" >"$dest"
    show "results/$parent/artifacts.sha256" | awk -v f="$name" -v dest="$dest" '$2==f{print $1 "  " dest}' |
        sha256sum --strict --status -c -
}
stage g434_parent_peak_registration_1766875 registration.json
stage qumond_peak_l13_ic_1768731 registration.json shifts.json
stage g451_trace_ic_models_1802002 report.json seed.json
stage g451_region_history_1860287 parent_cells.csv.gz
for f in expansion.json snapshots.txt sources.sha256; do stage g451_expansion_1884603 "$f"; done
stage g451_mode_forces_1884696 mode_forces.json
stage g451_external_1893929 response.json
grep -E '/runs/g451_[a-z0-9]+_q_[0-9]+/' sources.sha256 >qumond.sha256
test "$(awk 'END{print NR}' qumond.sha256)" = 20
sha256sum --strict --status -c qumond.sha256
while read -r stage _ p; do
    [[ "$p" == "$base"/runs/g451_"$stage"_q_*/output_*/data_*.h5 && -f "$p" && ! -L "$p" ]]
    dir=$(dirname "$(dirname "$p")")
    (cd "$dir"
     test -f COMPLETE
     test ! -e FAILED
     grep -Fq "  ${p#"$dir"/}" checkpoint.sha256
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
done <snapshots.txt
sha256sum *.py *.json parent_cells.csv.gz snapshots.txt revision.txt job.sbatch policy.txt \
    sources.sha256 qumond.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_external_mesh.py
sha256sum --strict --status -c inputs.sha256 qumond.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 qumond.sha256 \
    snapshots.txt mesh.json >artifacts.sha256
echo G451_MESH_VERIFIED >COMPLETE
