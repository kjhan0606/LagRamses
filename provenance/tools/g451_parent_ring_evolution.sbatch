#!/bin/bash
#SBATCH --job-name=rar-g451-z39-parent-rings
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_z39_parent_rings_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_z39_parent_rings_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_parent_ring_evolution.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
old=$base/analysis/g451_parent_rings_1918681
frames=$base/analysis/g451_pair_update_1890162
latest=$base/analysis/g451_z39_q_diagnosis_1913386
run=$base/runs/g451_z39_q_1910324
(cd "$old"; test ! -e FAILED; grep -Fxq G451_PARENT_RINGS_VERIFIED COMPLETE
 grep -Fxq 93a44638e117b7cf4055b38e3e2cddc0e11dc2a2 revision.txt
 echo '645ddd6fec424d4bdc74e2cb9ff69076e162600b20ee61221c7e3ea31d9d519c  parent_rings.json' | sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256 parents.sha256)
cmp "$old/measurements.json" "$frames/measurements.json"
(cd "$frames"; test ! -e FAILED; grep -Fxq 'G451_PAIR_VERIFIED step621' COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
(cd "$latest"; test ! -e FAILED; grep -Fxq G451_Q39_AND_HLLC_DIAGNOSTIC_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256
 cmp result.json <(show results/g451_z39_q_diagnosis_1913386/result.json))
save=output_00005/data_00005.h5
snapshot=$run/$save
test -f "$snapshot"
test ! -L "$snapshot"
(cd "$run"; test ! -e FAILED; grep -Fxq 'G451_Z39_VERIFIED q' COMPLETE
 grep -Fq "  $save" checkpoint.sha256
 sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
 grep -Eq '^[[:space:]]*mond_type=1[[:space:]]*$' effective.nml
 grep -Eq '^[[:space:]]*mond_mu_type=1[[:space:]]*$' effective.nml
 grep -Eq '^[[:space:]]*a0_mond=1\.2d-8[[:space:]]*$' effective.nml
 grep -Eq '^[[:space:]]*g_ext_mond=0\.,0\.,0\.[[:space:]]*$' effective.nml)
out=$base/analysis/g451_z39_parent_rings_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
printf '%s\n' 'Read-only comparison of two verified QUMOND epochs and the z=39 uniform exterior response on the same parent mesh. Zero new simulation snapshots or backups.' >policy.txt
cp "$latest/result.json" diagnosis.json
cp "$old/parent_rings.json" z49_parent_rings.json
cp "$frames/measurements.json" z49_frames.json
sha256sum "$old"/{COMPLETE,artifacts.sha256,parent_rings.json} "$frames"/{COMPLETE,artifacts.sha256,measurements.json} \
    "$latest"/{COMPLETE,artifacts.sha256,result.json} "$run"/{COMPLETE,artifacts.sha256,checkpoint.sha256,effective.nml} >parents.sha256
for name in g451_parent_ring_evolution test_g451_parent_ring_evolution g451_parent_ring_forces test_g451_parent_ring_forces g451_ring_environment \
    test_g451_ring_environment peak_uniform_force rar_zoom_source rar_zoom_ring_forces analyze_qumond_spherical_reference \
    rar_zoom_gas_rotation lcdm_g205_spatial_refinement_z49 ramses_snapshot_units ngc2403_radial_contrast; do
    show "tools/$name.py" >"$name.py"
done
python=/home/kjhan/miniconda3/bin/python
"$python" -sB -m unittest test_g451_parent_ring_evolution test_g451_parent_ring_forces test_g451_ring_environment >validation.txt 2>&1
"$python" -sB g451_parent_ring_evolution.py "$snapshot" diagnosis.json z49_frames.json z49_parent_rings.json \
    >evolution.json
sha256sum --strict --status -c parents.sha256
sha256sum *.py job.sbatch revision.txt policy.txt parents.sha256 validation.txt diagnosis.json \
    z49_frames.json z49_parent_rings.json evolution.json >artifacts.sha256
echo G451_Z39_PARENT_RINGS_VERIFIED >COMPLETE
