#!/bin/bash
#SBATCH --job-name=rar-g451-well-replay
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=00:50:00
#SBATCH --nice=10000
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_well_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_well_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g451_well_clock_1919060
history=$base/analysis/g451_well_history_1918986
old=$base/runs/g451_step621_l_1804836
rev=$1
work=$2
[[ $# == 2 && $rev =~ ^[a-f0-9]{40}$ && $work =~ ^/gpfs/kjhan/RAR_QUMOND/runs/g451_well_clock_[a-zA-Z0-9]{8}$ ]]
[[ $SLURM_NTASKS == 8 && $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 16384 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_well_replay.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
test "$(realpath "$work")" = "$work"
cd "$work"
mkdir claimed
trap 'echo "$LINENO" >"$work/FAILED"' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
cp "$0" job.sbatch
echo "$rev" >revision.txt
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 17179869184
echo "4d66741db56095023d7b53e7c34f3f7829daee71de46c2b3e3c32b129c8f9ad8  decks.sha256" | sha256sum --strict --status -c -
sha256sum --strict --status -c decks.sha256
cat policy.txt
(cd "$build"; grep -Fxq G451_WELL_CLOCK_BUILT COMPLETE
 grep -Fxq 48eaef6104aa3fd79b1823caf5b8a0394c92b12e revision.txt
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 unchanged.sha256 parents.sha256 binary.sha256)
cmp "$build/g451_well_clock.f90" <(show tools/g451_well_clock.f90)
(cd "$history"; grep -Fxq G451_WELL_CANDIDATES_MEASURED COMPLETE
 grep -Fxq 989f65331d30a0412b2fb76e2d61e8eb551e4bf3 revision.txt
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
echo "ee40ee1e2b8866d4f07de3b20d2a7d65e8fcdd3a06bc74cc642ff1aba24ae336  $old/inputs.sha256" >parents.sha256
sha256sum "$build"/{artifacts.sha256,binary.sha256} "$history"/{artifacts.sha256,measurements.json} >>parents.sha256
sha256sum --strict --status -c parents.sha256
(cd "$old"; sha256sum --strict --status -c inputs.sha256)
cmp "$old/zoom_hydro_runtime.sh" <(show tools/zoom_hydro_runtime.sh)
cp "$history/measurements.json" history.json
cp "$history/parent_cells.csv.gz" .
cmp parent_cells.csv.gz <(show results/g451_region_history_1860287/parent_cells.csv.gz)
cmp "$history/sources.txt" <(show tools/g451_well_history.inputs)
for name in g451_well_replay g451_well_native test_g451_well_replay test_g451_gas_wells \
            g451_well_history g451_gas_wells ramses_snapshot_units zoom_paired_ages lcdm_g205_spatial_refinement_z49; do
    show "tools/$name.py" >"$name.py"
done
cmp g451_gas_wells.py "$history/g451_gas_wells.py"
cmp g451_well_history.py "$history/g451_well_history.py"
module purge
module load python/3.11
unset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python=/home/kjhan/miniconda3/bin/python
"$python" -sB -m unittest -v test_g451_gas_wells test_g451_well_replay >tests.log 2>&1 || { cat tests.log >&2; exit 1; }
sha256sum job.sbatch claimed/jobid revision.txt policy.txt decks.sha256 history.json parent_cells.csv.gz \
    *.py tests.log >inputs.sha256
for stage in extend step621; do
    out=$work/$stage
    [[ $(realpath "$out") == "$out" ]]
    cd "$out"
    read -r name number checkpoint summary deck < <(awk -v s="$stage" '$1==s && $2=="l" {print $3,$4,$5,$6,$7}' "$history/sources.txt")
    src=$base/runs/$name
    case "$stage/$name/$number" in
        extend/g451_extend_l_1804770/00003) marker=G451_EXTENDED_VERIFIED ;;
        step621/g451_step621_l_1804836/00004) marker=G451_STEP621_VERIFIED ;;
        *) exit 1 ;;
    esac
    grep -Fxq "$marker l" "$src/COMPLETE"
    printf '%s  %s\n' "$checkpoint" "$src/checkpoint.sha256" "$summary" "$src/summary.json" \
        "$deck" "$src/effective.nml" >source.sha256
    sha256sum --strict --status -c source.sha256
    (cd "$src"; sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    input=output_$number
    snapshot=$src/$input/data_$number.h5
    [[ $(realpath "$snapshot") == "$snapshot" && ! -e $src/$input/POISSON_PHI_VALID ]]
    "$python" -sB ../g451_well_replay.py prepare "$stage" "$snapshot"
    if [[ -f well_grid.txt ]]; then
        mkdir "$input"
        for file in COMPLETE info_$number.txt data_$number.h5 header_$number.txt cooling_$number.out sink_$number.{csv,info}; do
            test -f "$src/$input/$file"
            ln -s "$src/$input/$file" "$input/"
        done
        for item in ic{8..12} ssp; do ln -s "$old/$item" .; done
        ln -s "$build/source/bin/ramses_final3d" .
        cp "$old/zoom_hydro_runtime.sh" .
        sha256sum effective.nml selection.json source.sha256 well_grid.txt well_mask.bin \
            ramses_final3d zoom_hydro_runtime.sh ssp/* >before.sha256
        (cd "$work"; sha256sum --strict --status -c decks.sha256 inputs.sha256 parents.sha256)
        (model=l
         source zoom_hydro_runtime.sh
         export RAR_HDF5_PRESERVE_HILBERT=1
         env | grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)'|LC_ALL=C sort >runtime.txt
         srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
              --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null >launcher.log 2>&1)
        shopt -s nullglob
        dumps=(output_*); backups=(backup_*); logs=(rank_*.log); streams=(well_[12]_*.bin)
        [[ ${dumps[*]} == "$input" && ${#backups[@]} == 0 && ${#logs[@]} == 8 && ${#streams[@]} == 16 ]]
        for marker in 'Run completed' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' \
                'STELLAR_SOURCE_RESTART_IDENTITY_PASS' 'HDF5: streaming restore with saved Hilbert ownership'; do
            grep -Fq "$marker" rank_0.log
        done
        grep -Eq 'RAR_LCDM_RESTORED_DM_V1 +51043042 *$' rank_0.log
        test "$(grep -c 'Time elapsed since last coarse step:' rank_0.log)" = 1
        if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log; then
            echo INVALID_PHYSICS >"$work/FAILED"; exit 1
        fi
        sha256sum --strict --status -c before.sha256
        sha256sum rank_*.log launcher.log runtime.txt well_grid.txt before.sha256 >logs.sha256
    else
        echo NO_COMPLETE_PEAK >no_replay.txt
        sha256sum no_replay.txt >logs.sha256
    fi
    "$python" -sB ../g451_well_replay.py measure "$stage" "$snapshot"
    sha256sum effective.nml source.sha256 selection.json logs.sha256 measured.json >artifacts.sha256
    cd "$work"
done
"$python" -sB g451_well_replay.py combine
sha256sum --strict --status -c inputs.sha256 parents.sha256 decks.sha256
for stage in extend step621; do
    (cd "$stage"; sha256sum --strict --status -c source.sha256 logs.sha256 artifacts.sha256)
done
sha256sum inputs.sha256 parents.sha256 decks.sha256 */artifacts.sha256 comparison.json >artifacts.sha256
"$python" -sB g451_well_replay.py cleanup
sha256sum removed.tsv >>artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo G451_WELL_CLOCK_MEASURED >COMPLETE
