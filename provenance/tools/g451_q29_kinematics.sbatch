#!/bin/bash
#SBATCH --job-name=rar-g451-q29-kinematics
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --dependency=afterok:1913546
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q29_kinematics_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q29_kinematics_%j.err
# Read-only measurement of one original G451 writer before the matched analysis.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_JOB_ID =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_q29_kinematics.sbatch)
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
out=$base/analysis/g451_q29_kinematics_$SLURM_JOB_ID
run=$base/runs/g451_z29_q_1913546
parent=$base/runs/g451_z39_q_1910324
reference=$base/analysis/g451_pair_update_1923299
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 64*1024*1024 ))
mkdir "$out"
cd "$out"
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
printf '%s\n' "$rev" >revision.txt
cp "$0" job.sbatch
printf 'One QUMOND checkpoint and compact z39 reference. No dumps or backups. Budget 64 MiB. Free bytes %s.\n' "$free" >policy.txt
for tool in g451_q29_kinematics test_g451_q29_kinematics g451_region_history g451_birth_conditions \
    g451_rank_epoch g451_writer g451_centre_rings g451_gas_report g451_rotation_extent \
    peak_qpp_p3_epoch ramses_snapshot_units zoom_inner_spin zoom_tag_spin zoom_paired_ages \
    lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density rar_zoom_gas_rotation \
    ngc2403_radial_contrast rar_zoom_ring_forces; do
    show "tools/$tool.py" > "$tool.py"
done
grep -Fxq 'G451_PAIR_VERIFIED z39' "$reference/COMPLETE"
grep -Fxq 'e7331a8325078fe6eef3141507d146ec789888ad' "$reference/revision.txt"
(cd "$reference"; sha256sum --strict --status -c artifacts.sha256)
grep -Fxq "z39 $base/runs/g451_z39_l_1913267/output_00005/data_00005.h5 $parent/output_00005/data_00005.h5" "$reference/snapshots.txt"
for file in measurements.json report.json; do
    show "results/g451_pair_update_1923299/$file" > "$file"
    cmp "$file" "$reference/$file"
done
for file in origins.csv.gz membership.csv history.csv; do
    cp "$reference/$file" .
    grep -F "  $file" "$reference/inputs.sha256" | sha256sum --strict --status -c -
done
grep -Fxq 'G451_Z29_VERIFIED q' "$run/COMPLETE"
grep -Fxq '5f77ef659663a9f3c9d84b9ab5c793feb6e9c4a2' "$run/revision.txt"
grep -Fxq 'G451_Z39_VERIFIED q' "$parent/COMPLETE"
test ! -e "$run/FAILED"
(cd "$run"
 printf '%s  inputs.sha256\n' f4ac3ef7dc41ebab347530c2497ab25fbb2289097051585b4ab735031c53ffcb | sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 checkpoint.sha256
 grep -Fxq "$(sha256sum "$parent/checkpoint.sha256")" inputs.sha256
 grep -Fxq "$(sha256sum "$parent/artifacts.sha256")" inputs.sha256)
sha256sum "$reference"/{COMPLETE,artifacts.sha256,inputs.sha256,report.json,measurements.json} \
    "$run"/{COMPLETE,artifacts.sha256,checkpoint.sha256,inputs.sha256,summary.json,policy.json,effective.nml} \
    "$parent"/{COMPLETE,artifacts.sha256,checkpoint.sha256} >parents.sha256
sha256sum revision.txt policy.txt job.sbatch parents.sha256 *.py origins.csv.gz history.csv \
    membership.csv report.json measurements.json >inputs.sha256
"$py" -sB -m unittest -v test_g451_q29_kinematics >tests.txt 2>&1
"$py" -sB g451_q29_kinematics.py "$run" >kinematics.json
sha256sum --strict --status -c parents.sha256 inputs.sha256
sha256sum inputs.sha256 parents.sha256 tests.txt kinematics.json >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo G451_Q29_KINEMATICS_VERIFIED >COMPLETE
