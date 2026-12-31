#!/bin/bash
#SBATCH --job-name=rar-g451-l12-reader
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_capped_reader_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_capped_reader_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
model=$2
mode=$3
shift 3
[[ $rev =~ ^[a-f0-9]{40}$ ]]
case "$model" in
    l) donor=$base/runs/g451_epoch_l_1801900; ranks=8; ic_name=lcdm_peak_l13_ic_1772684 ;;
    q) donor=$base/runs/g451_epoch_q_1801899; ranks=16; ic_name=qumond_peak_l13_ic_1768731
       expected=4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9 ;;
    *) exit 2 ;;
esac
[[ $SLURM_NTASKS == "$ranks" ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_capped_reader.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
(cd "$donor"; grep -Fxq "G451_EPOCH_VERIFIED $model" COMPLETE
 grep -E '  (revision\.txt|ramses_final3d|effective\.nml|ssp/.*)$' inputs.sha256 |
   sha256sum --strict --status -c -)
exe=$donor/ramses_final3d
if [[ $model == l ]]; then
    [[ $1 =~ ^[1-9][0-9]*$ && $2 =~ ^[a-f0-9]{40}$ ]]
    build=$base/builds/g451_capped_reader_l_$1
    (cd "$build"; grep -Fxq G451_CAPPED_READER_L_BUILD_VERIFIED COMPLETE
     grep -Fxq "$2" revision.txt
     sha256sum --strict --status -c artifacts.sha256 parent.sha256 binary.sha256)
    exe=$build/source/bin/ramses_final3d
    expected=$(awk '$2=="source/bin/ramses_final3d"{print $1}' "$build/binary.sha256")
    shift 2
fi
case "$mode" in
    archive)
        [[ $# == 0 ]]
        view=$base/analysis/g451_grafic_cutoff_1911436
        source=$base/initial_conditions/$ic_name
        (cd "$view"; grep -Fxq 'GRAFIC_L12_CUTOFF_VERIFIED archive' COMPLETE
         cmp artifacts.sha256 <(show results/g451_grafic_cutoff_1911436/artifacts.sha256)
         sha256sum --strict --status -c artifacts.sha256 parents.sha256)
        (cd "$source"; cmp artifacts.sha256 <(show "results/$ic_name/artifacts.sha256")
         grep -E '  zoom/ics/level_0(08|09|10|11|12)/ic_' artifacts.sha256 |
            sha256sum --strict --status -c -)
        ;;
    g451)
        [[ $# == 4 && $1 =~ ^[1-9][0-9]*$ && $2 =~ ^[a-f0-9]{40}$ &&
           $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[a-f0-9]{40}$ ]]
        view=$base/analysis/g451_grafic_cutoff_$1
        hydro_view=$base/initial_conditions/g451_reader_inputs_$3
        (cd "$view"; grep -Fxq 'GRAFIC_L12_CUTOFF_VERIFIED g451' COMPLETE
         grep -Fxq "$2" revision.txt
         sha256sum --strict --status -c artifacts.sha256 parents.sha256 view_masks.sha256)
        (cd "$hydro_view"; grep -Fxq 'G451_PAIRED_READER_INPUTS_VERIFIED' COMPLETE
         grep -Fxq "$4" revision.txt
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256
         grep -E "  $model/ic(8|9|10|11|12)/ic_" views.sha256 | sha256sum --strict --status -c -)
        ;;
    *) exit 2 ;;
esac
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 8*1024**3 ))
out=$base/runs/g451_capped_reader_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cp "$exe" ramses_final3d
printf '%s  ramses_final3d\n' "$expected" | sha256sum --strict --status -c -
ln -s "$donor/ssp" ssp
for name in g451_capped_reader g451_grafic_cutoff lcdm_g434_music_replay lcdm_g434_metal_layout; do
    show "tools/$name.py" >"$name.py"
done
for name in check_qumond_cosmo_step check_grafic_zoom_reader; do
    git -C "$repo" show "$rev:tests/$name.py" >"$name.py"
done
show tools/zoom_hydro_runtime.sh >runtime.sh
py=/home/kjhan/miniconda3/bin/python
clean_py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE "$py" -sB "$@"; }
if [[ $mode == archive ]]; then
    clean_py g451_capped_reader.py stage_archive "$model" "$source/zoom/ics"
    grep -E "  $model/ic12/ic_refmap$" "$view/trial_masks.sha256" |
        sed "s|  $model/|  |" | sha256sum --strict --status -c -
else
    clean_py g451_capped_reader.py stage_g451 "$model" "$view/$model" "$hydro_view/$model"
fi
clean_py g451_capped_reader.py prepare "$model" "$donor/effective.nml"
printf '%s\n' "Native L12 GRAFIC initialization and one hydro step. AMR levelmax 20. noutput=1, aout=1.1, tout=1e100, foutput=fbackup=1000000000. Zero planned dumps or backups. Free bytes $free. Effective namelist $out/effective.nml." >policy.txt
cat policy.txt
sha256sum "$view/artifacts.sha256" "$donor/inputs.sha256" >parents.sha256
if [[ $model == l ]]; then
    sha256sum "$build/artifacts.sha256" >>parents.sha256
fi
if [[ $mode == archive ]]; then
    sha256sum "$source/artifacts.sha256" >>parents.sha256
else
    sha256sum "$hydro_view/artifacts.sha256" >>parents.sha256
fi
sha256sum ic*/ic_* >reader_fields.sha256
sha256sum job.sbatch revision.txt policy.txt effective.nml ramses_final3d *.py runtime.sh \
    parents.sha256 reader_fields.sha256 >inputs.sha256
source runtime.sh
if [[ $model == l ]]; then
    export RAR_GRAFIC_INIT_REFMAP=1
fi
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null
shopt -s nullglob
outputs=(output_[0-9]* backup_*)
logs=(rank_*.log)
test "${#outputs[@]}" = 0 && test "${#logs[@]}" = "$ranks"
for f in "${logs[@]}"; do
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$f"; then
        exit 1
    fi
done
clean_py g451_capped_reader.py verify "$model" >reader.json
sha256sum --strict --status -c inputs.sha256 parents.sha256 reader_fields.sha256
if [[ $mode == archive ]]; then
    while IFS= read -r file; do
        [[ $file =~ ^ic(8|9|10|11|12)/ic_(refmap|pvar_[0-9]{5})$ && -f $file && ! -L $file ]]
        rm -- "$file"
    done <archive_fields.txt
fi
sha256sum "${logs[@]}" >logs.sha256
sha256sum job.sbatch revision.txt policy.txt effective.nml inputs.sha256 logs.sha256 \
    parents.sha256 reader_fields.sha256 reader.json >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256 logs.sha256
echo "G451_CAPPED_READER_VERIFIED $mode $model" >COMPLETE
