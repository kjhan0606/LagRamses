#!/bin/bash
#SBATCH --job-name=rar-g451-full-cdm
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=00:35:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_parent_cdm_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_parent_cdm_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_parent_cdm.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
src=$base/analysis/g451_pair_update_1890162
cutout=$base/analysis/g451_cdm_force_1916958
environment=$base/analysis/g451_ring_env_1916664
parent=$base/analysis/g451_parent_rings_1916772
verify(){
    (cd "$1"; test ! -e FAILED; grep -Fxq "$2" COMPLETE; sha256sum --strict --status -c artifacts.sha256)
}
verify "$src" 'G451_PAIR_VERIFIED step621'
verify "$cutout" G451_CDM_FORCE_REPLAY_VERIFIED
verify "$environment" G451_RING_ENVIRONMENT_VERIFIED
verify "$parent" G451_PARENT_RINGS_VERIFIED
out=$base/analysis/g451_parent_cdm_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cp "$src"/{snapshots.txt,report.json,measurements.json} .
cp "$cutout"/cdm_force.json "$environment"/environment.json "$parent"/parent_rings.json .
sha256sum "$src"/{artifacts.sha256,COMPLETE,snapshots.txt,report.json,measurements.json} \
    "$cutout"/{artifacts.sha256,COMPLETE,cdm_force.json} \
    "$environment"/{artifacts.sha256,COMPLETE,environment.json} \
    "$parent"/{artifacts.sha256,COMPLETE,parent_rings.json} >parents.sha256
read -r stage l q extra <snapshots.txt
[[ $stage == step621 && -z $extra ]]
check_snapshot(){
    local model=$1 snapshot=$2 job=$3
    local run=$base/runs/g451_step621_"$model"_$job
    [[ $snapshot == "$run/output_00004/data_00004.h5" && -f $snapshot && ! -L $snapshot ]]
    (cd "$run"
     grep -Fxq "G451_STEP621_VERIFIED $model" COMPLETE
     grep -Fq '  output_00004/data_00004.h5' checkpoint.sha256
     sha256sum --strict --status -c checkpoint.sha256)
}
check_snapshot l "$l" 1804836 &
left_check=$!
check_snapshot q "$q" 1804835 &
right_check=$!
wait "$left_check"
wait "$right_check"
for snapshot in "$l" "$q"; do
    run=$(dirname "$(dirname "$snapshot")")
    sha256sum "$run"/{COMPLETE,checkpoint.sha256} >>parents.sha256
done
for name in g451_parent_cdm test_g451_parent_cdm g451_parent_ring_forces test_g451_parent_ring_forces \
    g451_ring_environment test_g451_ring_environment g451_paired_force g451_birth_conditions zoom_paired_ages \
    peak_uniform_force rar_zoom_source rar_zoom_ring_forces analyze_qumond_spherical_reference \
    rar_zoom_gas_rotation lcdm_g205_spatial_refinement_z49 ramses_snapshot_units ngc2403_radial_contrast; do
    show "$name.py" >"$name.py"
done
python=/home/kjhan/miniconda3/bin/python
"$python" -sB -m unittest test_g451_parent_cdm test_g451_parent_ring_forces >validation.txt 2>&1
"$python" -sB g451_parent_cdm.py "$l" "$q" report.json measurements.json cdm_force.json environment.json parent_rings.json >parent_cdm.json
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 snapshots.txt report.json measurements.json cdm_force.json \
    environment.json parent_rings.json ./*.py validation.txt parent_cdm.json >artifacts.sha256
echo G451_PARENT_CDM_VERIFIED >COMPLETE
