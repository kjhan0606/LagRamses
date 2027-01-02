#!/bin/bash
#SBATCH --job-name=rar-g451-l12-common
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --time=20:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l12_epoch_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l12_epoch_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
model=$2
reader_id=$3
hours=$4
[[ $# == 4 && $rev =~ ^[a-f0-9]{40}$ && $reader_id =~ ^[1-9][0-9]*$ && $hours =~ ^[0-9]{2}$ ]]
case "$model" in
    l) ranks=8; initial=1801736; epoch=1801900
       binary=$base/builds/g451_capped_reader_l_1911552/source/bin/ramses_final3d ;;
    q) ranks=16; initial=1801737; epoch=1801899
       binary=$base/runs/peak_qpp_p3_epoch_q_1793174/ramses_final3d ;;
    *) exit 2 ;;
esac
[[ $SLURM_NTASKS == "$ranks" && $SLURM_CPUS_PER_TASK == 1 ]]
(( SLURM_MEM_PER_CPU > 0 && SLURM_MEM_PER_CPU % 1024 == 0 ))
gib=$((SLURM_MEM_PER_CPU / 1024))
[[ $(scontrol -o show job "$SLURM_JOB_ID") == *"TimeLimit=$hours:00:00 "* ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_l12_epoch.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
prior=$base/runs/g451_capped_reader_$reader_id
old=$base/runs/g451_first_${model}_$initial
reference=$base/runs/g451_epoch_${model}_$epoch
census=$base/analysis/zoom_first_mass_1801836
(cd "$prior"; grep -Fxq "G451_CAPPED_READER_VERIFIED g451 $model" COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256 logs.sha256 reader_fields.sha256)
cmp "$prior/ramses_final3d" "$binary"
(cd "$old"; grep -Fxq "G451_INITIAL_STEP_VERIFIED $model" COMPLETE
 sha256sum --strict --status -c artifacts.sha256 logs.sha256)
(cd "$census"; grep -Fxq ZOOM_TAGGED_GAS_MASS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
out=$base/runs/g451_l12_epoch_${model}_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cp "$prior"/{ramses_final3d,effective.nml,runtime.sh,reader_fields.sha256} .
cp "$prior"/{g451_capped_reader.py,g451_grafic_cutoff.py,lcdm_g434_music_replay.py,lcdm_g434_metal_layout.py,check_grafic_zoom_reader.py,check_qumond_cosmo_step.py} .
cp "$census/$model.json" control.json
for level in {8..12}; do ln -s "$prior/ic$level" .; done
ln -s "$prior/ssp" ssp
parents=("$prior"/{artifacts.sha256,inputs.sha256,reader.json} "$old/artifacts.sha256" "$census/artifacts.sha256")
for member in l:1801900 q:1801899; do
    m=${member%:*}
    path=$base/runs/g451_epoch_${m}_${member#*:}
    (cd "$path"; grep -Fxq "G451_EPOCH_VERIFIED $m" COMPLETE; sha256sum --strict --status -c artifacts.sha256)
    cp "$path/summary.json" "archive_$m.json"
    parents+=("$path/artifacts.sha256" "$path/checkpoint.sha256")
done
sha256sum "${parents[@]}" >parents.sha256
for name in g451_l12_epoch.py g451_l13_continue.py g451_resources.py zoom_epoch.py peak_qpp_p3_epoch.py; do
    show "$name" >"$name"
done
sacct -P --units=K -j "$reader_id,$initial,$epoch" -o \
    JobID,State,ExitCode,AllocCPUS,NTasks,MaxRSS,ElapsedRaw >accounting.psv
py(){ env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH -u PYTHONHOME \
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -sB "$@"; }
py g451_l12_epoch.py prepare "$model" "$prior" "$reference" "$old" "$gib" "$((10#$hours))" >policy.json
printf '%s\n' "G451 common-input L12 hydrodynamics. One scheduled dump, zero backups. Effective input $out/effective.nml."
cat policy.json
sha256sum job.sbatch revision.txt effective.nml policy.json initial.json control.json archive_?.json \
    reader_fields.sha256 parents.sha256 accounting.psv ramses_final3d runtime.sh ./*.py ssp/* >inputs.sha256
source runtime.sh
if [[ $model == l ]]; then export RAR_GRAFIC_INIT_REFMAP=1; fi
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null
shopt -s nullglob
outputs=(output_[0-9]* backup_*)
logs=(rank_*.log)
[[ ${outputs[*]} == output_00001 && ${#logs[@]} == "$ranks" ]]
grep -Fxq 00001 output_00001/COMPLETE
test ! -L output_00001/data_00001.h5
if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|nonpositive raw evolving|godunov[+]sync lev=|Too many iterations in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "${logs[@]}"; then exit 1; fi
py g451_capped_reader.py verify "$model" >reader.json
py g451_l12_epoch.py verify "$model" "$prior" >summary.json
sha256sum --strict --status -c inputs.sha256 parents.sha256 reader_fields.sha256
sha256sum "${logs[@]}" >logs.sha256
sha256sum output_00001/{COMPLETE,data_00001.h5,info_00001.txt} >checkpoint.sha256
sha256sum job.sbatch revision.txt policy.json inputs.sha256 effective.nml reader.json summary.json \
    logs.sha256 checkpoint.sha256 >artifacts.sha256
echo "G451_L12_EPOCH_VERIFIED $model" >COMPLETE
