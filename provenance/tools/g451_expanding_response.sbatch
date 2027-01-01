#!/bin/bash
#SBATCH --job-name=rar-g451-expanding-response
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_expanding_response_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_expanding_response_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONOPTIMIZE PYTHONHOME PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
cmp "$0" <(show tools/g451_expanding_response.sbatch)
parent=g451_direction_response_1918904
source=$base/analysis/$parent
seed=$base/initial_conditions/g451_seed_pair_1801685
zero=$base/runs/g451_epoch_q_1801899
newton=$base/runs/g451_fixed_n_1891724
applied=$base/runs/g451_direction_p1_1909415
out=$base/analysis/g451_expanding_response_$SLURM_JOB_ID
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 268435456
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read three verified gas snapshots. Save numerical summaries and diagnostics only. No evolution, dumps or backups.' >output_policy.txt
cmp "$source/artifacts.sha256" <(show results/$parent/artifacts.sha256)
(cd "$source"; grep -Fxq G451_DIRECTION_RESPONSE_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cmp "$newton/checkpoint.sha256" <(show results/g451_fixed_n_1891724/checkpoint.sha256)
grep -Fxq G451_EPOCH_VERIFIED\ q "$zero/COMPLETE"
grep -Fxq G451_FIXED_GAS_VERIFIED "$newton/COMPLETE"
grep -Fxq 'G451_DIRECTION_VERIFIED p1' "$applied/COMPLETE"
(cd "$seed"; sha256sum --strict --status -c "$source/initial.sha256")
cp "$source"/{parent_cells.csv.gz,initial.sha256,controls.json,curvature.json,measurement.json} .
cp "$source/response.json" direction.json
for f in g451_direction_response g451_curvature g451_translation g451_wave_pair peak_uniform_force \
    rar_zoom_source analyze_qumond_spherical_reference lcdm_g205_spatial_refinement_z49 \
    lcdm_g434_trace_density zoom_paired_ages ramses_snapshot_units;do
    show "tools/$f.py" > "$f.py"
    cmp "$f.py" "$source/$f.py"
done
for f in g451_expanding_response test_g451_expanding_response;do
    show "tools/$f.py" > "$f.py"
done
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_expanding_response >tests.txt 2>&1
for arm in "$zero" "$newton" "$applied";do
    (cd "$arm"
     test ! -e FAILED
     grep -Fq '  output_00001/data_00001.h5' checkpoint.sha256
     sha256sum --strict -c checkpoint.sha256)
done >source_checks.txt
sha256sum *.py *.json parent_cells.csv.gz initial.sha256 job.sbatch revision.txt output_policy.txt \
    "$source"/{inputs.sha256,artifacts.sha256} "$zero/checkpoint.sha256" "$newton"/{checkpoint.sha256,summary.json} \
    "$applied/checkpoint.sha256" >inputs.sha256
srun --ntasks=1 --cpus-per-task=2 "$py" -sB g451_expanding_response.py "$seed" \
    "$zero/output_00001/data_00001.h5" "$newton/output_00001/data_00001.h5" "$applied/output_00001/data_00001.h5"
sha256sum --strict --status -c inputs.sha256
sha256sum result.json tests.txt source_checks.txt inputs.sha256 >artifacts.sha256
echo G451_EXPANDING_RESPONSE_VERIFIED >COMPLETE
