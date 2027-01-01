#!/bin/bash
#SBATCH --job-name=rar-g451-q-transition
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_transition_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_transition_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
src=$base/runs/g451_live_epoch_asCoYWrs
l13=$base/runs/g451_first_q_1914869
l12=$base/runs/g451_capped_reader_1914116
sync=$base/builds/g451_l13_q_birth_sync_1916390
cool=$base/builds/g451_l13_q_cooling_1915893
rev=$1
root=$2
[[ $# == 2 && $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_q_transition.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 2*1024**3 ))
if [[ $root == stage ]]; then
    root=$(mktemp -d "$base/runs/g451_q_transition_XXXXXXXX")
    cd "$root"
    cp "$src"/{runtime.sh,cooling.sh} .
    echo "$rev" >revision.txt
    cat >parents.sha256 <<EOF
0aa08d8b057d54002cb6bec46dc09a8c20f4a5fdd933e959ddc826ec68d16903  $src/inputs.sha256
141de52797318a506881ed8ff755f5c1b97d3d15814b6ca6a18c95ea968ca334  runtime.sh
38d1344066a0603f1925f2b35fd765588838de701f782f09626c875fe9ab4369  cooling.sh
cbab46d6fd796002e910f3bc51b9ad4d3f99a2f8c8d8d54c3adcb41263254bbd  $l13/ramses_final3d
4030fb87f765a407427eafd4f93bf0a20ac456b14537d16c08f1a7508f2f22a9  $l12/ramses_final3d
EOF
    sha256sum --strict --status -c parents.sha256
    cmp runtime.sh "$l13/runtime.sh"
    cmp runtime.sh "$l12/runtime.sh"
    (cd "$src"; grep '  b/' inputs.sha256 | sha256sum --strict --status -c -)
    for test in l13 fallback l12; do
        mkdir -p "$test/b"
        for f in ssp ic3 ic4 ic5; do ln -s "$src/b/$f" "$test/b/"; done
        for arm in through cut resume; do
            d=$test/b/$arm
            if [[ $test == fallback && $arm != resume ]]; then
                ln -s "../../l13/b/$arm" "$d"
                continue
            fi
            mkdir "$d"
            cp "$src/b/$arm/effective.nml" "$d/"
            if [[ $arm == resume ]]; then ln -s ../cut/output_00001 "$d/"; fi
            grep -E '^ (nrestart|nstepmax|noutput|aout|tout|match_aout|foutput|fbackup)=' "$d/effective.nml" |
                paste -sd ' ' | sed "s|^|$root/$d/effective.nml |" >>policy.txt
        done
    done
    echo "QUMOND small box, 4 ranks. Nine scheduled dumps at up to 52 MiB each, 468 MiB total. No backups. Free bytes $free." >>policy.txt
    sha256sum *.sh parents.sha256 revision.txt policy.txt {l13,l12}/b/*/effective.nml fallback/b/resume/effective.nml >stage.sha256
    cat policy.txt
    echo "$root"
    exit 0
fi
[[ $root == "$base"/runs/g451_q_transition_???????? && $SLURM_NTASKS == 4 &&
   $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 2048 ]]
cd "$root"
test "$root" = "$(pwd -P)"
mkdir claimed
echo "$SLURM_JOB_ID" >claimed/id
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
sha256sum --strict --status -c stage.sha256 parents.sha256
(cd "$src"; grep '  b/' inputs.sha256 | sha256sum --strict --status -c -)
for variant in birth_sync cooling; do
    release=$sync
    if [[ $variant == cooling ]]; then release=$cool; fi
    show "provenance/tools/g451_l13_q_$variant.sha256" >"$variant.sha256"
    (cd "$release"; sha256sum --strict --status -c "$root/$variant.sha256" parents.sha256)
    (cd "$l13"; sha256sum --strict --status -c "$release/baseline.sha256")
done
for mod in g451_q_transition g451_live_epoch_check g451_live_header g451_live_audit g451_qbh_pair \
    g451_stellar_ranks g451_repack g451_hilbert zoom_resume g434_sink_tree_summary \
    g451_population peak_qpp_p3_epoch ramses_snapshot_units; do
    show "provenance/tools/$mod.py" >"$mod.py"
done
for mod in check_grafic_zoom_reader check_qumond_cosmo_step; do show "tests/$mod.py" >"$mod.py"; done
show patch/cuRamses/hilbert.f90 >hilbert.f90
show provenance/results/g451_live_epoch_check_1899696/b.json >reference.json
sha256sum job.sbatch claimed/id *.py hilbert.f90 reference.json stage.sha256 birth_sync.sha256 cooling.sha256 \
    "$sync/ramses_final3d" "$cool/ramses_final3d" >inputs.sha256
cat policy.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
model=q
for test in l13 fallback l12; do
    out=$root/$test/b
    for arm in through cut resume; do
        if [[ $test == fallback && $arm != resume ]]; then continue; fi
        (
        binary=$l13
        case "$test/$arm" in
            l12/*) binary=$l12 ;;
            l13/resume) binary=$sync ;;
            fallback/resume) binary=$cool ;;
        esac
        source "$root/runtime.sh"
        unset RAR_QUMOND_SECANT_GUESS
        export RAR_QUMOND_EVOLVE_DT=0.05 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
        export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
        export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_SINK_SITE_LEDGER=1
        cd "$out/$arm"
        test "$PWD" = "$(pwd -P)"
        cmp effective.nml "$src/b/$arm/effective.nml"
        for f in ssp ic3 ic4 ic5; do test "../$f" -ef "$src/b/$f"; done
        if [[ $arm == resume ]]; then
            test output_00001 -ef "$out/cut/output_00001"
            grep -Fxq 00001 output_00001/COMPLETE
            export RAR_HDF5_PRESERVE_HILBERT=1
        fi
        env | grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
        cmp <(grep -E '^(RAR_|PHASE0_)' runtime.txt) <(sed "s|$src/b/|$out/|g" "$src/b/$arm/runtime.txt" |grep -E '^(RAR_|PHASE0_)')
        echo "$test $arm $binary"
        shopt -s nullglob
        dumps=(output_* backup_*)
        if [[ $arm == resume ]]; then [[ ${dumps[*]} == output_00001 ]]; else [[ ${#dumps[@]} == 0 ]]; fi
        srun --ntasks=4 --cpus-per-task=1 --mpi=pmi2 --cpu-bind=cores --distribution=block:block \
          --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log "$binary/ramses_final3d" effective.nml </dev/null >launcher.log 2>&1
        bash "$root/cooling.sh" . 4
        for marker in 'Run completed' RAR_QUMOND_FFT_PRECOND_V1 RAR_QUMOND_EVOLVE_END_V1; do grep -Fq "$marker" rank_0.log; done
        if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|godunov[+]sync lev=|MPI_ABORT|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]|nonpositive raw evolving|Too many iterations in solve_cooling' rank_*.log; then exit 1; fi
        dumps=(output_* backup_*)
        logs=(rank_*.log)
        [[ ${#logs[@]} == 4 ]]
        if [[ $arm == cut ]]; then [[ ${dumps[*]} == output_00001 ]]; else [[ ${dumps[*]} == 'output_00001 output_00002' ]]; fi
        for d in "${dumps[@]}"; do
            grep -Fxq "${d#output_}" "$d/COMPLETE"
            if [[ ! -L $d ]]; then
                f=$d/data_${d#output_}.h5
                [[ -s $f && ! -L $f && $(stat -c %s "$f") -le 54525952 ]]
                (cd "$root"; sha256sum "$test/b/$arm/$f" >>snapshots.sha256)
            fi
        done
        )
    done
done
test "$(grep -c '.h5$' snapshots.sha256)" = 9
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONHOME -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB g451_q_transition.py
sha256sum --strict --status -c inputs.sha256 snapshots.sha256 stage.sha256 parents.sha256
sha256sum {l13,l12}/b/*/{rank_*.log,runtime.txt} fallback/b/resume/{rank_*.log,runtime.txt} >logs.sha256
sha256sum inputs.sha256 snapshots.sha256 logs.sha256 summary.json */comparison.json */diagnostic.json >artifacts.sha256
echo G451_Q_TRANSITION_MEASURED >COMPLETE
