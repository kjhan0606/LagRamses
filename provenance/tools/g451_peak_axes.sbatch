#!/bin/bash
#SBATCH --job-name=rar-g451-peak-axes
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_peak_axes_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_peak_axes_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
model=$2
[[ $# == 2 && $rev =~ ^[a-f0-9]{40}$ && $model =~ ^[lq]$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_peak_axes.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_peak_axes_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$model" >model.txt
echo 'Read two G451 snapshots. Record only small force tables and logs. No new snapshots or backups.' >policy.txt
earlier=$base/analysis/g451_pair_update_1890162
check_table(){
    local path=$1 marker=$2
    (cd "$path"; test ! -e FAILED; grep -Fxq "$marker" COMPLETE; sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$path"/{COMPLETE,artifacts.sha256,revision.txt} >>parents.sha256
}
check_table "$earlier" 'G451_PAIR_VERIFIED step621'
for f in measurements.json report.json; do
    cmp "$earlier/$f" <(show "results/g451_pair_update_1890162/$f")
done
cp "$earlier/measurements.json" earlier.json
cp "$earlier/report.json" earlier_report.json
if [[ $model == q ]]; then
    old=$base/runs/g451_step621_q_1804835
    new=$base/runs/g451_z39_q_1910324
    reference=$base/analysis/g451_z39_parent_rings_1923641
    check_table "$reference" G451_Z39_PARENT_RINGS_VERIFIED
    cmp "$reference/evolution.json" <(show results/g451_z39_exterior_1923641/evolution.json)
    cmp "$reference/diagnosis.json" <(show results/g451_z39_q_diagnosis_1913386/result.json)
    cp "$reference/diagnosis.json" later.json
    cp "$reference/evolution.json" .
else
    old=$base/runs/g451_step621_l_1804836
    new=$base/runs/g451_z39_l_1913267
    reference=$base/analysis/g451_pair_update_1923299
    check_table "$reference" 'G451_PAIR_VERIFIED z39'
    grep -Fxq e7331a8325078fe6eef3141507d146ec789888ad "$reference/revision.txt"
    grep -Fxq "z39 $new/output_00005/data_00005.h5 $base/runs/g451_z39_q_1910324/output_00005/data_00005.h5" "$reference/snapshots.txt"
    cp "$reference/measurements.json" later.json
    cp "$reference/report.json" later_report.json
fi
check_run(){
    local path=$1 stage=$2 n=$3
    (cd "$path"
     test ! -e FAILED
     grep -Fxq "G451_${stage}_VERIFIED $model" COMPLETE
     test -f "output_$n/data_$n.h5" && test ! -L "output_$n/data_$n.h5" || exit 1
     for file in "output_$n/data_$n.h5" "output_$n/info_$n.txt"; do grep -Fq "  $file" checkpoint.sha256; done
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
     grep -E '  effective\.nml$' inputs.sha256 | sha256sum --strict --status -c -
     if [[ $model == q ]]; then
         grep -Eq '^[[:space:]]*mond_type=1[[:space:]]*$' effective.nml
         grep -Eq '^[[:space:]]*mond_mu_type=1[[:space:]]*$' effective.nml
         grep -Eq '^[[:space:]]*a0_mond=1\.2d-8[[:space:]]*$' effective.nml
         grep -Eq '^[[:space:]]*g_ext_mond=0\.,0\.,0\.[[:space:]]*$' effective.nml
     fi)
    sha256sum "$path"/{COMPLETE,artifacts.sha256,checkpoint.sha256,effective.nml}
}
check_run "$old" STEP621 00004 >earlier.sha256 &
previous_pid=$!
check_run "$new" Z39 00005 >later.sha256 &
current_pid=$!
status=0
wait "$previous_pid" || status=$?
wait "$current_pid" || status=$?
(( status == 0 ))
cat earlier.sha256 later.sha256 >>parents.sha256
grep -Fq '"hydro_transport": "llf_sonic_minmod"' "$new/policy.json"
sha256sum "$new/policy.json" >>parents.sha256
for name in g451_peak_axes test_g451_peak_axes g451_radial_flow zoom_paired_ages \
    test_g451_ring_environment g451_ring_environment peak_uniform_force \
    rar_zoom_source rar_zoom_ring_forces analyze_qumond_spherical_reference rar_zoom_gas_rotation \
    lcdm_g205_spatial_refinement_z49 ramses_snapshot_units ngc2403_radial_contrast; do
    show "tools/$name.py" >"$name.py"
done
python=/home/kjhan/miniconda3/bin/python
"$python" -sB -m unittest test_g451_peak_axes test_g451_ring_environment >validation.txt 2>&1
"$python" -sB g451_peak_axes.py "$model" "$old/output_00004/data_00004.h5" \
    "$new/output_00005/data_00005.h5" >axes.json
sha256sum --strict --status -c parents.sha256
sha256sum *.py *.json job.sbatch revision.txt model.txt policy.txt earlier.sha256 later.sha256 parents.sha256 validation.txt >artifacts.sha256
echo "G451_PEAK_AXES_VERIFIED $model" >COMPLETE
