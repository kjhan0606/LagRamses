#!/bin/bash
#SBATCH --job-name=rar-g451-hydro-compare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_hydro_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_hydro_compare_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1; mixed=$2; matched=$3; stage=$4
[[ $# == 4 && $rev =~ ^[a-f0-9]{40}$ && $mixed =~ ^[1-9][0-9]*$ && $matched =~ ^[1-9][0-9]*$ ]]
[[ ( $stage == z39 && $mixed != "$matched" ) || ( $stage == step621 && $mixed == "$matched" ) ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_hydro_compare.sbatch")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_hydro_compare_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for tool in g451_hydro_compare g451_centre_rings g451_gas_report rar_zoom_ring_forces \
    rar_zoom_gas_rotation ramses_snapshot_units lcdm_g205_spatial_refinement_z49 \
    lcdm_g434_trace_density ngc2403_radial_contrast zoom_tag_spin; do
    git -C "$repo" show "$rev:provenance/tools/$tool.py" >"$tool.py"
done
declare -A read_checkpoints=()
for pair in "$mixed" "$matched"; do
    src=$base/analysis/g451_pair_update_${pair}
    grep -Fxq "G451_PAIR_VERIFIED $stage" "$src/COMPLETE"
    (cd "$src"; sha256sum --strict --status -c artifacts.sha256 sources.sha256)
    sha256sum "$src"/{COMPLETE,artifacts.sha256,report.json,measurements.json,snapshots.txt} >>parents.sha256
    read -r recorded l q extra <"$src/snapshots.txt"
    [[ $recorded == "$stage" && -z $extra ]]
    for model in l q; do
        snapshot=${!model}
        prefix=$base/runs/g451_${stage}_${model}_
        suffix=${snapshot#"$prefix"}
        [[ $snapshot == "$prefix"* && $suffix =~ ^[1-9][0-9]*/output_([0-9]{5})/data_([0-9]{5})[.]h5$ ]]
        [[ ${BASH_REMATCH[1]} == "${BASH_REMATCH[2]}" && -f $snapshot && ! -L $snapshot ]]
        run=$(dirname "$(dirname "$snapshot")")
        checkpoint=$run/checkpoint.sha256
        grep -Fxq "$(sha256sum "$checkpoint")" "$src/sources.sha256"
        if [[ -z ${read_checkpoints[$checkpoint]:-} ]];then
            (cd "$run"; grep -Fq "  ${snapshot#"$run"/}" checkpoint.sha256
             sha256sum --strict --status -c checkpoint.sha256)
            sha256sum "$checkpoint" >>parents.sha256
            read_checkpoints[$checkpoint]=1
        fi
    done
done
sha256sum -- *.py job.sbatch revision.txt parents.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_hydro_compare.py "$base" "$mixed" "$matched" "$stage" >comparison.json
sha256sum --strict --status -c parents.sha256 inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 comparison.json >artifacts.sha256
echo "G451_HYDRO_COMPARE_VERIFIED $stage" >COMPLETE
