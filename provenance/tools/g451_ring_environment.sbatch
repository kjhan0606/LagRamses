#!/bin/bash
#SBATCH --job-name=rar-g451-ring-env
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_ring_env_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_ring_env_%j.err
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
cmp "$0" <(show g451_ring_environment.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
src=$base/analysis/g451_pair_update_1890162
(cd "$src"
 test ! -e FAILED
 grep -Fxq 'G451_PAIR_VERIFIED step621' COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
out=$base/analysis/g451_ring_env_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cp "$src"/{snapshots.txt,report.json,measurements.json} .
sha256sum "$src"/{artifacts.sha256,COMPLETE,snapshots.txt,report.json,measurements.json} >parents.sha256
read -r stage l q extra <snapshots.txt
run=$base/runs/g451_step621_q_1804835
[[ $stage == step621 && -z $extra && $q == "$run/output_00004/data_00004.h5" && -f $q && ! -L $q ]]
(cd "$run"
 grep -Fxq 'G451_STEP621_VERIFIED q' COMPLETE
 grep -Fq '  output_00004/data_00004.h5' checkpoint.sha256
 sha256sum --strict --status -c checkpoint.sha256)
sha256sum "$run"/{COMPLETE,checkpoint.sha256} >>parents.sha256
for name in g451_ring_environment test_g451_ring_environment rar_zoom_source rar_zoom_ring_forces \
    analyze_qumond_spherical_reference rar_zoom_gas_rotation lcdm_g205_spatial_refinement_z49 \
    ramses_snapshot_units ngc2403_radial_contrast; do
    show "$name.py" >"$name.py"
done
python=/home/kjhan/miniconda3/bin/python
"$python" -sB -m unittest test_g451_ring_environment >validation.txt 2>&1
"$python" -sB g451_ring_environment.py "$q" report.json measurements.json >environment.json
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 snapshots.txt report.json measurements.json \
    ./*.py validation.txt environment.json >artifacts.sha256
echo G451_RING_ENVIRONMENT_VERIFIED >COMPLETE
