#!/bin/bash
#SBATCH --job-name=rar-g451-z39-fft-replay
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=6G
#SBATCH --time=01:10:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_z39_fft_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_z39_fft_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
prior=$base/runs/g451_z39_q_1910324
reader=$base/runs/g451_z29_check_q_1913486
build=$base/builds/g451_qdirect_reader_1897171
compiler_source=$base/builds/peak_morton_1793072
rev=$1 mode=$2
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show() { git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_z39_fft_replay.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
grep -Fxq G451_QDIRECT_BUILT "$build/COMPLETE"
test ! -e "$build/FAILED"
test ! -e "$prior/FAILED"
python=/home/kjhan/miniconda3/bin/python
checkpoint=output_00005/data_00005.h5
arms=(reference_first shared_first shared_second reference_second)

if [[ $mode == stage ]]; then
    [[ $# == 2 ]]
    free=$(df -B1 --output=avail "$base" | tail -1)
    (( free > 4*1024**3 ))
    out=$(mktemp -d "$base/analysis/g451_z39_fft_replay_XXXXXXXX")
    cd "$out"
    trap 'echo "$LINENO" >STAGE_FAILED' ERR
    cp "$0" job.sbatch
    echo "$rev" >revision.txt
    for name in g451_z39_fft_replay.py g451_regrid.py g451_fft_pair_native.patch; do
        show "$name" >"$name"
    done
    cp "$reader/zoom_hydro_runtime.sh" .
    for name in check_qumond_cosmo_step check_grafic_zoom_reader; do
        git -C "$repo" show "$rev:tests/$name.py" >"$name.py"
        cmp "$reader/$name.py" "$name.py"
    done
    env -u LD_LIBRARY_PATH -u PYTHONPATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" -sB -c 'import g451_z39_fft_replay'
    git -C "$repo" show "$rev:provenance/results/g451_region_history_1860287/parent_cells.csv.gz" >parent_cells.csv.gz
    cat >parents.sha256 <<EOF_PARENTS
3de6f8bda8672bb0d118322c071882f9eb5a46305ed8a710c0a88a07e8f48f37  $prior/checkpoint.sha256
b88952ec6c89263dd3ee22a1ccdd1c5172dc2f28dcd7a03b87e70f15bdd7c9c3  $prior/artifacts.sha256
7b5be2fc8587bf7f1a873bdee80d1b50cbb95bc4cc46848e850815ac03186f78  $prior/ramses_final3d
5b08fddd9662cf326cced867681f7def68eb272a21eed424e945c841f8e83875  $reader/effective.nml
141de52797318a506881ed8ff755f5c1b97d3d15814b6ca6a18c95ea968ca334  $reader/zoom_hydro_runtime.sh
e6f09d99c805e903500d65cdf4cadf00401321b6b7e5531704f45fd254e19f8d  $build/artifacts.sha256
c17cac5ea29321c51799d132f23348ae055f09437dea171d479e34670dba9d8d  $compiler_source/artifacts.sha256
EOF_PARENTS
    sha256sum --strict --status -c parents.sha256
    test "$(stat -Lc %s "$prior/$checkpoint")" = 10883748248
    sed 's/^ nstepmax=781$/ nstepmax=782/' "$reader/effective.nml" >effective.nml
    cmp "$reader/effective.nml" <(sed 's/^ nstepmax=782$/ nstepmax=781/' effective.nml)
    for setting in nrestart=5 nstepmax=782 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 \
        fbackup=1000000000 cosmo=.true. hydro=.true. poisson=.true. pic=.true. use_mond=.true. use_fftw=.true. \
        abort_on_mg_nonconvergence=.true. sink_AGN=.true. smbh=.true. agn=.true. cooling=.true. metal=.true. \
        "riemann='llf'" slope_type=9 rt=.false. "radiation_transport='none'" dust_mass_enabled=.false.; do
        grep -Fxq "$setting" <(sed 's/^ *//' effective.nml)
    done
    printf '%s\n' \
        "Replays of three steps starting at G451 QUMOND step 779, redshift 39 on 64 MPI ranks." \
        "Four arms in reference, shared FFT, shared FFT, reference order on the same allocation." \
        "Effective input: $out/effective.nml. Existing input checkpoint: $prior/$checkpoint." \
        "noutput=1 at unreachable aout=1.1, tout=1e100, foutput=fbackup=1e9." \
        "New snapshots and backups: 0. Reserved working space: 4 GiB. Free bytes: $free." >policy.txt
    sha256sum job.sbatch revision.txt parents.sha256 policy.txt effective.nml *.py *.patch \
        parent_cells.csv.gz zoom_hydro_runtime.sh >inputs.sha256
    cat policy.txt
    printf '%s\n' "$out"
    exit 0
fi

[[ $mode == run && $# == 3 && $3 =~ ^/gpfs/kjhan/RAR_QUMOND/analysis/g451_z39_fft_replay_[A-Za-z0-9]{8}$ ]]
[[ $SLURM_NTASKS == 64 && $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 6144 ]]
root=$3
cd "$root"
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
printf '%s\n' "$SLURM_JOB_ID" >claimed/jobid
sha256sum --strict --status -c inputs.sha256 parents.sha256
(cd "$prior"; sha256sum --strict --status -c checkpoint.sha256)
(cd "$reader"; grep -E '  ssp/' inputs.sha256 | sha256sum --strict --status -c -)
stat -Lc '%d %i %s %y %z' "$prior/$checkpoint" >checkpoint_identity.before
(cd "$build"; sha256sum --strict --status -c artifacts.sha256 unchanged.sha256 binary.sha256)
cmp "$prior/ramses_final3d" "$build/source/bin/ramses_final3d"
mkdir -p source/bin source/patch/lagRamses
cp "$build/source/bin/"*.{o,mod} source/bin/
src=source/patch/lagRamses
cp "$compiler_source/$src/"{amr_index.h,qumond_composite.f90,qumond_composite_runtime.f90} "$src/"
cp "$build/link.txt" .
grep -Ev 'source/bin/(qumond_composite|qumond_composite_runtime)\.(o|mod)$' "$build/unchanged.sha256" >unchanged.sha256
grep 'source/bin/restore_hdf5\.o$' "$build/binary.sha256" >>unchanged.sha256
sha256sum --strict --status -c unchanged.sha256
for name in qumond_composite qumond_composite_runtime; do
    grep "^mpiifx .* -c ../patch/lagRamses/$name.f90 -o $name.o$" "$compiler_source/make.log" >>compile.txt
done
test "$(wc -l <compile.txt)" = 2
sha256sum "$src/"* compile.txt link.txt unchanged.sha256 >build_inputs.sha256
patch --batch --fuzz=0 -d source -p1 <g451_fft_pair_native.patch >patch.log
model=q out=$root
source zoom_hydro_runtime.sh
mpiifx --version >compiler.txt
cmp "$build/compiler.txt" compiler.txt
read -ra link <link.txt
(cd source/bin
 while read -ra compile; do "${compile[@]}"; done <../../compile.txt
 "${link[@]}") >build.log 2>&1
sha256sum --strict --status -c unchanged.sha256
grep -aq RAR_QUMOND_FFT_SETUP_V1 source/bin/ramses_final3d
sha256sum "$prior/ramses_final3d" source/bin/ramses_final3d source/bin/{qumond_composite,qumond_composite_runtime}.{o,mod} \
    "$src/"*.f90 >binaries.sha256

scontrol show hostnames "$SLURM_JOB_NODELIST" >hosts.txt
for arm in "${arms[@]}"; do
(
    mkdir -p "$root/$arm/output_00005"
    cd "$root/$arm"
    ln -s ../effective.nml .
    for name in ssp ic{8..12}; do ln -s "$reader/$name" .; test -e "$name"; done
    for name in COMPLETE info_00005.txt data_00005.h5; do
        test -f "$prior/output_00005/$name"
        ln -s "$prior/output_00005/$name" output_00005/
    done
    out=$PWD model=q
    source ../zoom_hydro_runtime.sh
    export RAR_HDF5_PRESERVE_HILBERT=1 RAR_STELLAR_BIRTH_LEDGER=1
    export RAR_QUMOND_GUESS_SAMPLE=1 RAR_QUMOND_GMRES_PROFILE=1
    exe=$prior/ramses_final3d
    if [[ $arm == shared_* ]]; then exe=$root/source/bin/ramses_final3d; fi
    ldd "$exe" >libraries.txt
    if grep -Fq 'not found' libraries.txt; then exit 1; fi
    TIMEFORMAT='%3R'
    { time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
        --output=rank_%t.log --error=rank_%t.log bash -c '
            mask=$(sed -n "s/^Cpus_allowed_list:[[:space:]]*//p" /proc/self/status)
            printf "G451_FFT_CPU_PLACEMENT_V1 %s %s %s\n" "$(hostname -s)" "$SLURM_PROCID" "$mask"
            exec "$@"
        ' replay "$exe" effective.nml </dev/null; } >launcher.log 2>timing.txt
    shopt -s nullglob
    outputs=(output_[0-9]*); backups=(backup_*); logs=(rank_*.log)
    [[ "${outputs[*]}" == output_00005 && ${#backups[@]} == 0 && ${#logs[@]} == 64 ]]
    test "$checkpoint" -ef "$prior/$checkpoint"
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "${logs[@]}"; then
        exit 1
    fi
    sha256sum "${logs[@]}" launcher.log timing.txt >logs.sha256
)
done
env -u LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" -sB \
    g451_z39_fft_replay.py . >comparison.json
sha256sum --strict --status -c inputs.sha256 parents.sha256 binaries.sha256
stat -Lc '%d %i %s %y %z' "$prior/$checkpoint" >checkpoint_identity.after
cmp checkpoint_identity.before checkpoint_identity.after
sha256sum inputs.sha256 parents.sha256 build_inputs.sha256 compiler.txt compile.txt link.txt \
    binaries.sha256 hosts.txt checkpoint_identity.{before,after} claimed/jobid */logs.sha256 comparison.json >artifacts.sha256
echo G451_Z39_FFT_REPLAY_VERIFIED >COMPLETE
