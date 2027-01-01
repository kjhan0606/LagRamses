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
case "$mode" in
    stage|run)
        variant=shared label=fft description="shared FFT"
        reference=$prior/ramses_final3d
        ;;
    stage-sparse|run-sparse)
        variant=sparse label=sparse description="sparse MPI exchange"
        reference=$prior/ramses_final3d
        grep -Fxq 'G451_Z39_VERIFIED q' "$prior/COMPLETE"
        grep -Fxq G451_Q39_FIXED_RESTART_VERIFIED "$reader/COMPLETE"
        ;;
    stage-remap|run-remap)
        variant=remap label=remap description="remapped initial guesses"
        objects=$base/analysis/g451_birth_sync_1916390
        release=$base/builds/g451_l13_q_birth_sync_1916390
        reference=$release/ramses_final3d
        grep -Fxq G451_L13_Q_BIRTH_SYNC_BINARY_VERIFIED "$release/COMPLETE"
        grep -Fxq G451_QUMOND_BIRTH_SYNC_VERIFIED "$objects/COMPLETE"
        grep -Fxq 'G451_Z39_VERIFIED q' "$prior/COMPLETE"
        grep -Fxq G451_Q39_FIXED_RESTART_VERIFIED "$reader/COMPLETE"
        (cd "$release"; sha256sum --strict --status -c <(show g451_l13_q_birth_sync.sha256))
        cmp "$reference" "$objects/source/bin/ramses_final3d"
        ;;
    *) exit 2 ;;
esac
arms=(reference_first "${variant}_first" "${variant}_second" reference_second)

if [[ $mode == stage* ]]; then
    [[ $# == 2 ]]
    free=$(df -B1 --output=avail "$base" | tail -1)
    (( free > 4*1024**3 ))
    out=$(mktemp -d "$base/analysis/g451_z39_${label}_replay_XXXXXXXX")
    cd "$out"
    trap 'echo "$LINENO" >STAGE_FAILED' ERR
    cp "$0" job.sbatch
    echo "$rev" >revision.txt
    if [[ $variant == remap ]]; then
        # Apply only the previously tested guess change to the released source.
        runtime=patch/lagRamses/qumond_composite_runtime.f90
        git -C "$repo" diff --full-index 057190887c8c7136747de8c7921b309fee187268 \
            e4532378abb3bf406c91f917555967034d1e86bf -- "$runtime" >remap.patch
        patch --batch --fuzz=0 -o candidate.f90 "$objects/source/$runtime" <remap.patch
        cmp candidate.f90 <(git -C "$repo" show "9fb9539eafc49250d8e8631792329065df0e87a6:$runtime")
        echo "44ddbb926e5c6c2e2c770c4f84339779604cf3d501d76fc0835f467639434300  candidate.f90" | sha256sum --strict --status -c -
    elif [[ $variant == sparse ]]; then
        solver=patch/lagRamses/qumond_composite.f90
        old=057190887c8c7136747de8c7921b309fee187268
        sparse=828d85c34e75daad15870b2d861f98ee03451be8
        cmp "$compiler_source/source/$solver" <(git -C "$repo" show "$old:$solver")
        git -C "$repo" diff --full-index "$old" "$sparse" -- "$solver" >g451_fft_pair_native.patch
        git -C "$repo" show "$sparse:$solver" >sparse.f90
        echo "68f7d76423f8c5f1055430d73b7519db066c5ac5dc0f1cd31745c2e17a6b38e4  sparse.f90" | sha256sum --strict --status -c -
        cmp sparse.f90 <(patch --batch --fuzz=0 --silent -o - "$compiler_source/source/$solver" <g451_fft_pair_native.patch)
    else
        show g451_fft_pair_native.patch >g451_fft_pair_native.patch
    fi
    for name in g451_z39_fft_replay.py g451_regrid.py; do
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
    if [[ $variant == remap ]]; then
        cat >>parents.sha256 <<EOF_RELEASE
20b7828f3bcee5c8607713f48d3965179d733835d833efc4ec6f2aca9dce9fb5  $objects/candidate.sha256
71218bc98d2fa10d43699d5270702e182d93447f52f2bf5729e94f2354dc97bc  $objects/unchanged_objects.sha256
03c328060a8fd1c8767f59e372a0c91a165e10a954a84580c9a0a2c95e8dde04  $objects/qumond_composite_runtime.compile
68cb32dbbec0f8b112d17df1811b3c743c9add30d9ac3432cedf1b8f05a33791  $objects/link.txt
06fd86358aee0cedf65bf5f5f63918ef707a02c924bfe7b1024637b3a940bcc2  $objects/source/patch/lagRamses/amr_index.h
d2b6c33240f76ea7a076a7017afca6887be216ed17fe9c665398657aef66f9b7  $objects/compiler.txt
965bf0685e7b4963a37e951639bc95ddaa8c40ac9777a64c7db9d6160fc5ffe3  $reference
EOF_RELEASE
        (cd "$objects"; sha256sum --strict --status -c candidate.sha256)
    fi
    sha256sum --strict --status -c parents.sha256
    test "$(stat -Lc %s "$prior/$checkpoint")" = 10883748248
    sed 's/^ nstepmax=781$/ nstepmax=782/' "$reader/effective.nml" >effective.nml
    cmp "$reader/effective.nml" <(sed 's/^ nstepmax=782$/ nstepmax=781/' effective.nml)
    for setting in nrestart=5 nstepmax=782 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 \
        fbackup=1000000000 cosmo=.true. hydro=.true. poisson=.true. pic=.true. use_mond=.true. use_fftw=.true. \
        abort_on_mg_nonconvergence=.true. sink_AGN=.true. smbh=.true. agn=.true. cooling=.true. metal=.true. \
        levelmin=8 levelmax=20 nremap=0 nsubcycle=13*1 ngridtot=40000000 nparttot=4194304 \
        omega_m=0.0493017 omega_b=0.0493017 omega_l=0.9506983 h0=67.36 maxiter_fine=100 \
        'informat="hdf5"' gamma=1.6666666666666667 eps_star=0.01 haardt_madau=.true. \
        "riemann='llf'" slope_type=9 rt=.false. "radiation_transport='none'" dust_mass_enabled=.false.; do
        grep -Fxq "$setting" <(sed 's/^ *//' effective.nml)
    done
    printf '%s\n' \
        "Replays of three steps starting at G451 QUMOND step 779, redshift 39 on 64 MPI ranks." \
        "Four arms in reference, $description, $description, reference order on the same allocation." \
        "Effective input: $out/effective.nml. Existing input checkpoint: $prior/$checkpoint." \
        "noutput=1 at unreachable aout=1.1, tout=1e100, foutput=fbackup=1e9." \
        "New snapshots and backups: 0. Reserved working space: 4 GiB. Free bytes: $free." >policy.txt
    sha256sum job.sbatch revision.txt parents.sha256 policy.txt effective.nml *.py *.patch \
        parent_cells.csv.gz zoom_hydro_runtime.sh >inputs.sha256
    if [[ $variant == remap ]]; then sha256sum candidate.f90 >>inputs.sha256; fi
    if [[ $variant == sparse ]]; then sha256sum sparse.f90 >>inputs.sha256; fi
    cat policy.txt
    printf '%s\n' "$out"
    exit 0
fi

[[ $mode == run* && $# == 3 && $3 =~ ^/gpfs/kjhan/RAR_QUMOND/analysis/g451_z39_${label}_replay_[A-Za-z0-9]{8}$ ]]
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
mkdir -p source/bin source/patch/lagRamses
src=source/patch/lagRamses
model=q out=$root
source zoom_hydro_runtime.sh
mpiifx --version >compiler.txt
if [[ $variant == remap ]]; then
    (cd "$objects"; sha256sum --strict --status -c candidate.sha256)
    cmp "$objects/compiler.txt" compiler.txt
    cp "$objects/source/bin/"*.{o,mod} source/bin/
    cp "$objects/$src/amr_index.h" "$src/"
    cp candidate.f90 "$src/qumond_composite_runtime.f90"
    cp "$objects/link.txt" .
    cp "$objects/qumond_composite_runtime.compile" compile.txt
    cp "$objects/unchanged_objects.sha256" unchanged.sha256
    (cd source/bin; sha256sum --strict --status -c ../../unchanged.sha256)
    sha256sum "$src/"* compile.txt link.txt unchanged.sha256 >build_inputs.sha256
    read -ra compile <compile.txt
    read -ra link <link.txt
    (cd source/bin; "${compile[@]}"; "${link[@]}") >build.log 2>&1
    (cd source/bin; sha256sum --strict --status -c ../../unchanged.sha256)
    for marker in RAR_QUMOND_REGRID_GAS_HISTORY_V1 RAR_QUMOND_REGRID_SECANT_V1 RAR_QUMOND_REGRID_GUESS_V1; do
        grep -aq "$marker" source/bin/ramses_final3d
        if grep -aq "$marker" "$reference"; then exit 1; fi
    done
    sha256sum "$reference" source/bin/ramses_final3d source/bin/qumond_composite_runtime.{o,mod} \
        "$src/"*.f90 >binaries.sha256
else
    (cd "$build"; sha256sum --strict --status -c artifacts.sha256 unchanged.sha256 binary.sha256)
    cmp "$prior/ramses_final3d" "$build/source/bin/ramses_final3d"
    cp "$build/source/bin/"*.{o,mod} source/bin/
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
    cmp "$build/compiler.txt" compiler.txt
    read -ra link <link.txt
    (cd source/bin
     while read -ra compile; do "${compile[@]}"; done <../../compile.txt
     "${link[@]}") >build.log 2>&1
    sha256sum --strict --status -c unchanged.sha256
    if [[ $variant == sparse ]]; then
        cmp sparse.f90 "$src/qumond_composite.f90"
        cmp "$compiler_source/$src/qumond_composite_runtime.f90" "$src/qumond_composite_runtime.f90"
        grep -aq RAR_QUMOND_SPARSE_FFT_V1 source/bin/ramses_final3d
        # Both settings must use the same executable including the saved-domain reader.
        reference=$root/source/bin/ramses_final3d
    else
        grep -aq RAR_QUMOND_FFT_SETUP_V1 source/bin/ramses_final3d
    fi
    sha256sum "$prior/ramses_final3d" source/bin/ramses_final3d source/bin/{qumond_composite,qumond_composite_runtime}.{o,mod} \
        "$src/"*.f90 >binaries.sha256
fi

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
    exe=$reference
    if [[ $variant == sparse ]]; then
        [[ $RAR_QUMOND_MPI_FFT == 1 && $RAR_QUMOND_FFT_PRECOND == 1 ]]
        export RAR_QUMOND_SPARSE_FFT=0
    fi
    if [[ $arm == "${variant}_"* ]]; then
        exe=$root/source/bin/ramses_final3d
        if [[ $variant == sparse ]]; then export RAR_QUMOND_SPARSE_FFT=1; fi
        if [[ $variant == remap ]]; then
            export RAR_QUMOND_REGRID_GUESS=1 RAR_QUMOND_REGRID_SECANT=1 RAR_QUMOND_REGRID_GAS_HISTORY=1
        fi
    fi
    env | grep '^RAR_' | sort >runtime.txt
    export placement_label=${label^^}
    ldd "$exe" >libraries.txt
    if grep -Fq 'not found' libraries.txt; then exit 1; fi
    TIMEFORMAT='%3R'
    { time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
        --output=rank_%t.log --error=rank_%t.log bash -c '
            mask=$(sed -n "s/^Cpus_allowed_list:[[:space:]]*//p" /proc/self/status)
            printf "G451_${placement_label}_CPU_PLACEMENT_V1 %s %s %s\n" "$(hostname -s)" "$SLURM_PROCID" "$mask"
            exec "$@"
        ' replay "$exe" effective.nml </dev/null; } >launcher.log 2>timing.txt
    shopt -s nullglob
    outputs=(output_[0-9]*); backups=(backup_*); logs=(rank_*.log)
    [[ "${outputs[*]}" == output_00005 && ${#backups[@]} == 0 && ${#logs[@]} == 64 ]]
    test "$checkpoint" -ef "$prior/$checkpoint"
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "${logs[@]}"; then
        exit 1
    fi
    sha256sum "${logs[@]}" launcher.log timing.txt runtime.txt >logs.sha256
)
done
env -u LD_LIBRARY_PATH -u PYTHONPATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python" -sB \
    g451_z39_fft_replay.py . "$variant" >comparison.json
sha256sum --strict --status -c inputs.sha256 parents.sha256 binaries.sha256
stat -Lc '%d %i %s %y %z' "$prior/$checkpoint" >checkpoint_identity.after
cmp checkpoint_identity.before checkpoint_identity.after
sha256sum inputs.sha256 parents.sha256 build_inputs.sha256 compiler.txt compile.txt link.txt \
    binaries.sha256 hosts.txt checkpoint_identity.{before,after} claimed/jobid */logs.sha256 comparison.json >artifacts.sha256
echo "G451_Z39_${label^^}_REPLAY_VERIFIED" >COMPLETE
