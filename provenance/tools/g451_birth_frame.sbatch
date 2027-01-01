#!/bin/bash
#SBATCH --job-name=rar-g451-birth-frame
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_birth_frame_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_birth_frame_%j.err
# Read only. Arguments are source SHA, L13 epoch label, completed pair job and l or q.
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
[[ $# == 4 && $1 =~ ^[a-f0-9]{40}$ && $2 =~ ^z[0-9]+$ && $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[lq]$ ]]
rev=$1
label=$2
pair=$3
model=$4
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_birth_frame.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
source_dir=$base/analysis/g451_l13_${label}_pair_$pair
grep -Fxq "G451_L13_${label^^}_PAIR_VERIFIED" "$source_dir/COMPLETE"
out=$base/analysis/g451_birth_frame_${model}_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
printf '%s %s %s\n' "$label" "$pair" "$model" >selection.txt
cp "$0" job.sbatch
for name in g451_birth_frame g451_birth_conditions g451_birth_mass g451_feedback_replay \
            g451_first_rar_observer g451_l13_history g451_z49_registration g451_rotation_extent \
            g451_population g451_live_header peak_qpp_p3_epoch ramses_snapshot_units zoom_stellar_groups \
            rar_zoom_ring_forces rar_zoom_gas_rotation lcdm_g205_spatial_refinement_z49 ngc2403_radial_contrast; do
    show "$name.py" >"$name.py"
done
sha256sum job.sbatch revision.txt selection.txt *.py "$source_dir/artifacts.sha256" >inputs.sha256
"$py" -sB g451_birth_frame.py "$base" "$label" "$pair" "$model" >sensitivity.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt selection.txt sensitivity.json >artifacts.sha256
echo "G451_BIRTH_FRAME_VERIFIED $model" >COMPLETE
