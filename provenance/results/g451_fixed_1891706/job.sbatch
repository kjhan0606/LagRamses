#!/bin/bash
#SBATCH --job-name=rar-g451-fixed-check
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_fixed_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_fixed_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1; mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_fixed_gas.sbatch)
case $mode in
 check) [[ $# == 2 && $SLURM_NTASKS == 1 && $SLURM_MEM_PER_CPU == 4096 ]]
        out=$base/analysis/g451_fixed_$SLURM_JOB_ID ;;
 run)   [[ $# == 3 && $3 =~ ^[0-9]+$ && $SLURM_NTASKS == 16 && $SLURM_MEM_PER_CPU == 16384 ]]
        old=$base/analysis/g451_fixed_$3
        (cd "$old"; grep -Fxq G451_FIXED_INPUTS_VERIFIED COMPLETE; grep -Fxq "$rev" revision.txt
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        out=$base/runs/g451_fixed_n_$SLURM_JOB_ID ;;
 *) exit 2 ;;
esac
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch; echo "$rev" >revision.txt
q=$base/runs/g451_epoch_q_1801899
first=$base/runs/g451_newton_q_1802101
stage=$base/initial_conditions/g451_reader_inputs_1801722
echo "025e46c14f57ef7cffc91ac5407460530f6c200c45bf7bb0e80c26a996eb0c3f  $q/artifacts.sha256
65f1c8c439a69cfe6735306c0e775f2d74cfc8fc35cbf747177beac9cb9527f9  $first/artifacts.sha256" >parents.sha256
sha256sum --strict --status -c parents.sha256
grep -Fxq 'G451_EPOCH_VERIFIED q' "$q/COMPLETE"
grep -Fxq 'G451_NEWTON_CONTROL_VERIFIED q' "$first/COMPLETE"
for d in "$q" "$first"; do
    (cd "$d"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
    for level in {8..12}; do test "$d/ic$level" -ef "$stage/q/ic$level"; done
done
(cd "$q"; sha256sum --strict --status -c checkpoint.sha256)
(cd "$stage"
 grep -Fxq G451_PAIRED_READER_INPUTS_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256
 grep '  q/ic' views.sha256 | sha256sum --strict --status -c -)
cmp "$q/ramses_final3d" "$first/ramses_final3d"
cp "$first/ramses_final3d" .
ln -s "$first/ssp" ssp
for level in {8..12}; do ln -s "$stage/q/ic$level" .; done
for f in g451_fixed_gas g451_energy_audit g451_thermal lcdm_g205_spatial_refinement_z49 \
         peak_qpp_p3_epoch ramses_snapshot_units zoom_gravity_control; do
    show "provenance/tools/$f.py" >"$f.py"
done
for f in check_grafic_zoom_reader check_qumond_cosmo_step; do show "tests/$f.py" >"$f.py"; done
show provenance/tools/zoom_hydro_runtime.sh >zoom_hydro_runtime.sh
cmp <(tail -n +2 zoom_hydro_runtime.sh) <(sed -n '/^module purge$/,/^fi$/p' "$q/job.sbatch")
cmp <(tail -n +2 zoom_hydro_runtime.sh) <(sed -n '/^module purge$/,/^fi$/p' "$first/job.sbatch")
py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE -u PYTHONHOME OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    /home/kjhan/miniconda3/bin/python -sB g451_fixed_gas.py "$1" "$q" "$first"; }
py prepare
extra=()
if [[ $mode == run ]]; then
    cmp effective.nml "$old/effective.nml"
    cp "$old/reference.json" .
    extra=(reference.json "$old/artifacts.sha256")
fi
sha256sum job.sbatch revision.txt *.py zoom_hydro_runtime.sh effective.nml ramses_final3d policy.json \
    parents.sha256 "$q"/{artifacts,checkpoint}.sha256 "$first/artifacts.sha256" "$stage/views.sha256" \
    ssp/* "${extra[@]}" >inputs.sha256
if [[ $mode == check ]]; then
    py check
    sha256sum --strict --status -c inputs.sha256
    sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 effective.nml policy.json reference.json >artifacts.sha256
    echo G451_FIXED_INPUTS_VERIFIED >COMPLETE
    exit 0
fi
model=q
source zoom_hydro_runtime.sh
unset RAR_QUMOND_SEQUENTIAL_SEED
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null
shopt -s nullglob
logs=(rank_*.log); snapshots=(output_* backup_*)
[[ ${#logs[@]} == 16 && ${snapshots[*]} == output_00001 ]]
test -s output_00001/COMPLETE
grep -q 'Run completed' rank_0.log
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
for f in "${logs[@]}"; do
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$f"; then exit 1; fi
done
sha256sum rank_*.log >logs.sha256
sha256sum output_00001/{COMPLETE,data_00001.h5,info_00001.txt} >checkpoint.sha256
py compare
sha256sum --strict --status -c inputs.sha256 checkpoint.sha256
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 effective.nml policy.json \
    summary.json comparison.json logs.sha256 checkpoint.sha256 >artifacts.sha256
echo G451_FIXED_GAS_VERIFIED >COMPLETE
