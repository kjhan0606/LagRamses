#!/bin/bash
#SBATCH --job-name=rar-g451-env
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=9G
#SBATCH --time=00:25:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_env_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_env_%j.err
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
cmp "$0" <(show tools/g451_env.sbatch)
out=$base/analysis/g451_env_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Read seven G451 checkpoints. Compare exterior Newtonian fields of gas and total matter. No evolution, snapshots or backups." >policy.txt
for f in g451_env g451_six g451_expansion g451_mode_forces g451_paired_force g451_box_expansion \
    g451_gas_peaks g451_birth_conditions peak_uniform_force ramses_snapshot_units \
    lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density zoom_paired_ages; do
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
for f in targets.csv target_inputs.sha256; do stage g451_six_1894291 "$f"; done
for a in NGC2403 NGC1744 NGC7793 DDO47; do ln -s "$base/analysis/target_overlap_1801612/$a" .; done
sha256sum --strict --status -c sources.sha256 target_inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -c 'import g451_env as g; print(g.targets(),flush=True)'
sha256sum *.py *.json parent_cells.csv.gz snapshots.txt revision.txt job.sbatch policy.txt \
    sources.sha256 targets.csv target_inputs.sha256 >inputs.sha256
while read -r stage l q; do
    for p in "$l" "$q"; do
        if [[ $p == q_only && $stage == step621 ]]; then continue; fi
        [[ "$p" == "$base"/runs/g451_"$stage"_*/output_*/data_*.h5 && -f "$p" && ! -L "$p" ]]
        dir=$(dirname "$(dirname "$p")")
        (cd "$dir"
         test -f COMPLETE
         test ! -e FAILED
         grep -Fq "  ${p#"$dir"/}" checkpoint.sha256
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    done
done <snapshots.txt
"$py" -sB g451_env.py
sha256sum --strict --status -c inputs.sha256 sources.sha256 target_inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 sources.sha256 snapshots.txt \
    targets.csv target_inputs.sha256 fields.csv paired.csv checks.json >artifacts.sha256
echo G451_ENV_VERIFIED >COMPLETE
