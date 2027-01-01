#!/bin/bash
#SBATCH --job-name=rar-g451-l13-projected
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=02:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_projected_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_projected_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1 label=$2 pair=$3
[[ $# == 3 && $rev =~ ^[a-f0-9]{40}$ && $label =~ ^z(0|[1-9][0-9]?)$ && $pair =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_NODE == 6144 ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
py=/home/kjhan/miniconda3/bin/python
src=$base/analysis/g451_l13_${label}_pair_$pair
out=$base/analysis/g451_l13_${label}_projected_$SLURM_JOB_ID
cmp "$0" <(show g451_l13_projected.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
(cd "$src"
 test ! -e FAILED
 grep -Fxq "G451_L13_${label^^}_PAIR_VERIFIED" COMPLETE
 grep -Fxq "$rev" revision.txt
 sha256sum --strict --status -c artifacts.sha256)
cmp "$0" "$src/projected.sbatch"
cmp "$src/job.sbatch" <(show g451_l13_pair.sbatch)
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cp "$src"/{snapshots.txt,stellar_rar.json,rotation_review.json} .
export MPLCONFIGDIR=$out/mpl
echo 'Read two verified checkpoints and write galaxy maps, projected kinematics and matched-acceleration comparisons at specified beam widths. Zero new snapshots and backups.' >output_policy.txt
"$py" -sB -c 'import json,sys; report=json.load(open("rotation_review.json")); assert report["stage"]==sys.argv[1] and report["decision"]=="compare_stellar_frame_curves"' "l13-$label"
read -r phase l q extra <snapshots.txt
[[ $phase == "l13-$label" && -z $extra ]]
sha256sum "$src"/{artifacts.sha256,COMPLETE,snapshots.txt,stellar_rar.json,rotation_review.json} >parents.sha256
for model in l q; do
    snapshot=${!model}
    prefix=$base/runs/g451_l13_${label}_${model}_
    suffix=${snapshot#"$prefix"}
    [[ $snapshot == "$prefix"* && $suffix =~ ^[1-9][0-9]*/output_([0-9]{5})/data_([0-9]{5})[.]h5$ ]]
    [[ ${BASH_REMATCH[1]} == "${BASH_REMATCH[2]}" && -f $snapshot && ! -L $snapshot ]]
    run=$(dirname "$(dirname "$snapshot")")
    grep -Fxq "G451_L13_${label^^}_VERIFIED $model" "$run/COMPLETE"
    grep -Fxq "$(sha256sum "$run/checkpoint.sha256")" "$src/parents.sha256"
    (cd "$run"
     grep -Fq "  ${snapshot#"$run"/}" checkpoint.sha256
     sha256sum --strict --status -c checkpoint.sha256)
    sha256sum "$run"/{COMPLETE,checkpoint.sha256} >>parents.sha256
done
for name in g451_sky_rotation test_g451_sky_rotation g451_galaxy_figure lcdm_g205_spatial_refinement_z49 \
    rar_zoom_gas_rotation rar_zoom_matched_rar rar_zoom_force_convergence ngc2403_radial_contrast \
    ramses_snapshot_units analyze_qumond_spherical_reference g451_equal_acceleration test_g451_equal_acceleration \
    g451_l13_history test_g451_projection_chain g451_rotation_shape test_g451_rotation_shape; do show "$name.py" >"$name.py"; done
sha256sum job.sbatch revision.txt output_policy.txt *.py snapshots.txt stellar_rar.json \
    rotation_review.json parents.sha256 >inputs.sha256
"$py" -sB -m unittest -v test_g451_sky_rotation test_g451_equal_acceleration test_g451_rotation_shape >tests.log 2>&1 || { cat tests.log >&2; exit 1; }
"$py" -sB g451_sky_rotation.py snapshots.txt stellar_rar.json surface_mass.npz beam_rotation.json >projected_rotation.json
"$py" -sB g451_equal_acceleration.py stellar_rar.json projected_rotation.json >equal_acceleration.json
"$py" -sB g451_equal_acceleration.py stellar_rar.json beam_rotation.json --beam-series \
    --unblurred projected_rotation.json >beam_equal_acceleration.json
"$py" -sB g451_rotation_shape.py stellar_rar.json projected_rotation.json >rotation_shape.json
"$py" -sB g451_rotation_shape.py stellar_rar.json projected_rotation.json beam_rotation.json >rotation_shape_beams.json
"$py" -sB g451_galaxy_figure.py stellar_rar.json projected_rotation.json surface_mass.npz galaxy_pair.pdf
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 output_policy.txt tests.log \
    projected_rotation.json equal_acceleration.json surface_mass.npz galaxy_pair.pdf \
    beam_rotation.json beam_equal_acceleration.json rotation_shape.json rotation_shape_beams.json >artifacts.sha256
echo "G451_L13_${label^^}_PROJECTED_VERIFIED" >COMPLETE
