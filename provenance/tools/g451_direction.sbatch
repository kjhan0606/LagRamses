#!/bin/bash
#SBATCH --job-name=rar-g451-dir
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=16:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_direction_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_direction_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
q=$base/runs/g451_epoch_q_1801899
n=$base/runs/g451_fixed_n_1891724
first=$base/runs/g451_newton_q_1802101
pred=$base/analysis/g451_curvature_1908099
stage=$base/initial_conditions/g451_reader_inputs_1801722
rev=$1
mode=$2
shift 2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
if [[ $mode == check ]]; then
    [[ $# == 0 && $SLURM_NTASKS == 1 && $SLURM_MEM_PER_CPU == 8192 ]]
else
    [[ $SLURM_NTASKS == 16 && $SLURM_MEM_PER_CPU == 20480 ]]
fi
[[ $(git -C "$repo" remote get-url origin) == git@github.com:kjhan0606/LagRamses.git ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_direction.sbatch)
chain=(pilot p1 p2 m1 m2)
(( $# <= 4 ))
if [[ $mode == check ]];then
    out=$base/analysis/g451_direction_check_$SLURM_JOB_ID
else
    [[ $mode == ${chain[$#]} ]]
    out=$base/runs/g451_direction_${mode}_$SLURM_JOB_ID
fi
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$mode" > label.txt
echo "025e46c14f57ef7cffc91ac5407460530f6c200c45bf7bb0e80c26a996eb0c3f  $q/artifacts.sha256
650742e74f62792fddca28c7a10554b1960eb5b96bc12b9c8f274d94ef5cf3d7  $n/artifacts.sha256
65f1c8c439a69cfe6735306c0e775f2d74cfc8fc35cbf747177beac9cb9527f9  $first/artifacts.sha256
7fc8ff861bb702202d2c431476cef49798434326d91b9b9e7a58d8700ed1ba81  $pred/artifacts.sha256
853b62922fa52699ff4fd7c468cfa5937f94566b944c86bc9eae5e38177abe46  $stage/views.sha256" >parents.sha256
sha256sum --strict --status -c parents.sha256
grep -Fxq 'G451_EPOCH_VERIFIED q' "$q/COMPLETE"
grep -Fxq G451_FIXED_GAS_VERIFIED "$n/COMPLETE"
grep -Fxq 'G451_NEWTON_CONTROL_VERIFIED q' "$first/COMPLETE"
grep -Fxq G451_CURVATURE_VERIFIED "$pred/COMPLETE"
for d in "$pred" "$n" "$first" "$q";do
    (cd "$d";sha256sum --strict --status -c artifacts.sha256)
done
(cd "$pred";sha256sum --strict --status -c inputs.sha256)
(cd "$q";sha256sum --strict --status -c inputs.sha256 logs.sha256)
if [[ $mode == pilot || $mode == check ]];then
    (cd "$q";sha256sum --strict --status -c checkpoint.sha256)
    (cd "$n";sha256sum --strict --status -c inputs.sha256 logs.sha256 checkpoint.sha256)
fi
(cd "$stage"
 grep -Fxq G451_PAIRED_READER_INPUTS_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256
 grep '  q/ic' views.sha256 | sha256sum --strict --status -c -)
cp "$q/ramses_final3d" .
echo "4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9  ramses_final3d"|sha256sum --strict --status -c -
ln -s "$q/ssp" ssp
for l in {8..12};do
    test "$q/ic$l" -ef "$stage/q/ic$l"
    ln -s "$stage/q/ic$l" .
done
cp "$pred"/{response.json,parent_cells.csv.gz} .
for f in g451_direction g451_first_audit g451_fixed_gas g451_energy_audit g451_thermal \
         lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density peak_qpp_p3_epoch \
         ramses_snapshot_units zoom_gravity_control;do
    show "provenance/tools/$f.py" >"$f.py"
done
for f in check_grafic_zoom_reader check_qumond_cosmo_step;do show "tests/$f.py" >"$f.py";done
show provenance/tools/zoom_hydro_runtime.sh >zoom_hydro_runtime.sh
cmp <(tail -n +2 zoom_hydro_runtime.sh) <(sed -n '/^module purge$/,/^fi$/p' "$q/job.sbatch")
i=0
for id in "$@";do
    [[ $id =~ ^[1-9][0-9]*$ ]]
    key=${chain[$i]}
    old=$base/runs/g451_direction_${key}_$id
    grep -Fxq "G451_DIRECTION_VERIFIED $key" "$old/COMPLETE"
    cmp revision.txt "$old/revision.txt"
    (cd "$old";sha256sum --strict --status -c artifacts.sha256)
    if [[ $key == pilot ]];then
        cp "$old/reference.json" .
        cp "$old/$mode.nml" checked.nml
    else
        cmp reference.json "$old/reference.json"
        cp "$old/measurement.json" "$key.json"
    fi
    sha256sum "$old"/{artifacts.sha256,COMPLETE} >>parents.sha256
    i=$((i+1))
done
py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE -u PYTHONHOME OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    /home/kjhan/miniconda3/bin/python -sB g451_direction.py "$1" "$mode"; }
if [[ $mode == check ]];then
    module purge
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE -u PYTHONHOME OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
        /home/kjhan/miniconda3/bin/python -sB g451_direction.py prepare pilot
    sha256sum job.sbatch revision.txt label.txt *.py zoom_hydro_runtime.sh *.nml *.json parent_cells.csv.gz \
        ramses_final3d parents.sha256 ssp/* >inputs.sha256
    py validate
    sha256sum --strict --status -c inputs.sha256 parents.sha256
    sha256sum job.sbatch revision.txt label.txt inputs.sha256 parents.sha256 *.nml policy.json controls.json >artifacts.sha256
    echo G451_DIRECTION_CONTROLS_VERIFIED >COMPLETE
    exit 0
fi
py prepare
sha256sum job.sbatch revision.txt label.txt *.py zoom_hydro_runtime.sh *.nml *.json parent_cells.csv.gz \
    ramses_final3d parents.sha256 ssp/* >inputs.sha256
model=q
source zoom_hydro_runtime.sh
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null
shopt -s nullglob
logs=(rank_*.log); snapshots=(output_* backup_*)
[[ ${#logs[@]} == 16 ]]
grep -q 'Run completed' rank_0.log
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
for f in "${logs[@]}";do
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$f";then
        echo "Rejected $f" >FAILED;exit 1
    fi
done
sha256sum rank_*.log >logs.sha256
if [[ $mode == pilot ]];then
    [[ ${#snapshots[@]} == 0 ]]
else
    [[ ${snapshots[*]} == output_00001 ]]
    test -s output_00001/COMPLETE
    sha256sum output_00001/{COMPLETE,data_00001.h5,info_00001.txt} >checkpoint.sha256
fi
py finish
if [[ $mode == m2 ]];then cp measurement.json m2.json;py combine;fi
sha256sum --strict --status -c inputs.sha256 parents.sha256 logs.sha256
extra=()
if [[ $mode != pilot ]];then extra+=(measurement.json checkpoint.sha256);fi
if [[ $mode == m2 ]];then extra+=(contrast.json);fi
sha256sum job.sbatch revision.txt label.txt inputs.sha256 parents.sha256 logs.sha256 *.nml \
    policy.json reference.json "${extra[@]}" >artifacts.sha256
echo "G451_DIRECTION_VERIFIED $mode" >COMPLETE
