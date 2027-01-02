#!/bin/bash
#SBATCH --job-name=rar-g451-q29-remap
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=6G
#SBATCH --time=01:10:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --dependency=afterok:1913546
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q29_remap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q29_remap_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
prior=$base/runs/g451_z29_q_1913546
reader=$base/builds/g451_qdirect_reader_1897171
orig=$base/builds/peak_morton_1793072
native=patch/lagRamses/qumond_composite_runtime.f90
code=e4532378abb3bf406c91f917555967034d1e86bf
checkpoint=output_00006/data_00006.h5
rev=$1 mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show() { git -C "$repo" show "$rev:provenance/tools/$1"; }
py() {
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE OPENBLAS_NUM_THREADS=1 \
        MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -sB "$@"
}
storage() {
    local available
    available=$(df -PB1 . | awk 'END {print $4}')
    (( available >= 4294967296 ))
    echo "available_bytes=$available budget_bytes=4294967296 snapshots=0 backups=0"
}
cmp "$0" <(show g451_q29_remap.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
grep -Fxq G451_QDIRECT_BUILT "$reader/COMPLETE"
grep -Fxq 5f77ef659663a9f3c9d84b9ab5c793feb6e9c4a2 "$prior/revision.txt"
test ! -e "$prior/FAILED"
test ! -e "$reader/FAILED"

if [[ $mode == stage ]]; then
    root=$(mktemp -d "$base/analysis/g451_q29_remap_XXXXXXXX")
    cd "$root"
    cp "$0" job.sbatch
    echo "$rev" >revision.txt
    for name in g451_q29_remap g451_z39_fft_replay g451_regrid g451_rank_epoch g451_writer \
        test_g451_z39_replay test_g451_q29_remap; do
        show "$name.py" >"$name.py"
    done
    git -C "$repo" show "$rev:tests/check_qumond_cosmo_step.py" >check_qumond_cosmo_step.py
    git -C "$repo" show "$rev:tests/check_grafic_zoom_reader.py" >check_grafic_zoom_reader.py
    git -C "$repo" show "$rev:provenance/results/g451_region_history_1860287/parent_cells.csv.gz" >parent_cells.csv.gz
    git -C "$repo" show "$code:$native" >candidate.f90
    cp "$prior/zoom_hydro_runtime.sh" .
    cp "$reader/link.txt" .
    cp "$orig/source/patch/lagRamses/amr_index.h" .
    grep '^mpiifx .* -c ../patch/lagRamses/qumond_composite_runtime.f90 -o qumond_composite_runtime.o$' \
        "$orig/make.log" >compile.txt
    cat >parents.sha256 <<INPUT
e6f09d99c805e903500d65cdf4cadf00401321b6b7e5531704f45fd254e19f8d  $reader/artifacts.sha256
4b5f87f3aeecc5f7b719ba3843d74bf05861851dc3b52c87bac30595cc056404  $reader/unchanged.sha256
1a6372f656c3cc46214ee2a3e1977c18b79dfb73b9702af41cfebb0d32603ea5  $reader/binary.sha256
f4ac3ef7dc41ebab347530c2497ab25fbb2289097051585b4ab735031c53ffcb  $prior/inputs.sha256
7b5be2fc8587bf7f1a873bdee80d1b50cbb95bc4cc46848e850815ac03186f78  $prior/ramses_final3d
c01efe7ef06a70885c850a7694789477c88103848b8736b880829215c3c1f7e0  $prior/effective.nml
2e038530077f85f4f5ff0890d25803fbc5b234dd4bcb0a50d7af27287eb21394  $orig/source/$native
141de52797318a506881ed8ff755f5c1b97d3d15814b6ca6a18c95ea968ca334  zoom_hydro_runtime.sh
68cb32dbbec0f8b112d17df1811b3c743c9add30d9ac3432cedf1b8f05a33791  link.txt
03c328060a8fd1c8767f59e372a0c91a165e10a954a84580c9a0a2c95e8dde04  compile.txt
06fd86358aee0cedf65bf5f5f63918ef707a02c924bfe7b1024637b3a940bcc2  amr_index.h
f704ae86122f60814b68b33a82c4925d24661b047f9013015ce169cd7968ed02  candidate.f90
INPUT
    sha256sum --strict --status -c parents.sha256
    (cd "$reader"; sha256sum --strict --status -c artifacts.sha256 binary.sha256 unchanged.sha256)
    (cd "$prior"; sha256sum --strict --status -c inputs.sha256)
    grep -Ev 'source/bin/qumond_composite_runtime\.(o|mod)$' "$reader/unchanged.sha256" >unchanged.sha256
    grep 'source/bin/restore_hdf5\.o$' "$reader/binary.sha256" >>unchanged.sha256
    py -m unittest test_g451_z39_replay test_g451_q29_remap >tests.log 2>&1
    py g451_q29_remap.py stage
    for key in noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
        nstepmax=@STOP@ nrestart=6 nparttot=67108864 nsinkmax=2000 hydro=.true. use_mond=.true. \
        use_fftw=.true. cooling=.true. metal=.true. agn=.true. sink_AGN=.true. eps_star=0.01 \
        dust_mass_enabled=.false. rt=.false. "radiation_transport='none'"; do
        grep -Fxq "$key" <(sed 's/^ *//;s/ *$//' template.nml)
    done
    {
        echo "G451 z=29 QUMOND restart from 1913546. Test the initial guess on the production reader."
        echo "Reference, remap, remap, reference. After validation set nstepmax to saved step + 3."
        echo "Skip if particles, stellar births or sinks are present. No production files are changed."
        echo "namelist=$root/effective.nml"
        echo "noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000"
        echo "candidate=$code:$native"
        storage
    } >policy.txt
    sha256sum *.py *.txt template.nml parent_cells.csv.gz amr_index.h candidate.f90 job.sbatch \
        zoom_hydro_runtime.sh parents.sha256 unchanged.sha256 tests.log >inputs.sha256
    echo "$root"
    exit 0
fi

root=$3
[[ $mode == run && $root == "$base/analysis/g451_q29_remap_"???????? && $PWD == "$root" ]]
[[ $SLURM_NTASKS == 64 && $SLURM_CPUS_PER_TASK == 1 ]]
mkdir claimed
echo "$SLURM_JOB_ID" >claimed/jobid
trap 'echo "$LINENO" >FAILED' ERR
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
sha256sum --strict --status -c inputs.sha256 parents.sha256
cat policy.txt
storage
grep -Fxq 'G451_Z29_VERIFIED q' "$prior/COMPLETE"
(cd "$prior"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256 checkpoint.sha256)
sha256sum "$prior"/{summary.json,artifacts.sha256,checkpoint.sha256} >writer.sha256
stat -Lc '%d %i %s %y %z' "$prior/$checkpoint" >checkpoint_identity.before
py g451_q29_remap.py prepare >epoch.json
cat epoch.json
if [[ $(py -c 'import json; print(json.load(open("epoch.json"))["eligible"])') == False ]]; then
    echo G451_Q29_REMAP_POPULATED >SKIPPED
    exit 0
fi
sha256sum epoch.json effective.nml >settings.sha256

# The only replaced object is the module that predicts the new Poisson solution.
mkdir -p source/bin source/patch/lagRamses
cp "$reader/source/bin/"*.{o,mod} source/bin/
cp amr_index.h source/patch/lagRamses/
cp candidate.f90 "source/$native"
sha256sum --strict --status -c unchanged.sha256
out=$root model=q
source ./zoom_hydro_runtime.sh
mpiifx --version >compiler.txt
cmp "$reader/compiler.txt" compiler.txt
read -ra compile <compile.txt
read -ra link <link.txt
(cd source/bin; "${compile[@]}"; "${link[@]}") >build.log 2>&1
sha256sum --strict --status -c unchanged.sha256
reference=$prior/ramses_final3d
candidate=$root/source/bin/ramses_final3d
for marker in RAR_QUMOND_REGRID_GAS_HISTORY_V1 RAR_QUMOND_REGRID_SECANT_V1 RAR_QUMOND_REGRID_GUESS_V1; do
    grep -aq "$marker" "$candidate"
    if grep -aq "$marker" "$reference"; then false; fi
done
sha256sum "$reference" source/bin/ramses_final3d source/bin/qumond_composite_runtime.{o,mod} \
    "source/$native" >binaries.sha256
scontrol show hostnames "$SLURM_JOB_NODELIST" >hosts.txt
for arm in reference_first remap_first remap_second reference_second; do
    sha256sum --strict --status -c settings.sha256 binaries.sha256
    echo "$arm $root/effective.nml"
    storage
(
    mkdir -p "$root/$arm/output_00006"
    cd "$root/$arm"
    ln -s ../effective.nml .
    for name in ssp ic{8..12}; do ln -s "$prior/$name" .; test -e "$name"; done
    for name in COMPLETE info_00006.txt data_00006.h5; do
        test -f "$prior/output_00006/$name"
        ln -s "$prior/output_00006/$name" output_00006/
    done
    out=$PWD model=q
    source ../zoom_hydro_runtime.sh
    export RAR_HDF5_PRESERVE_HILBERT=1 RAR_STELLAR_BIRTH_LEDGER=1
    export RAR_QUMOND_GUESS_SAMPLE=1 RAR_QUMOND_GMRES_PROFILE=1
    [[ $RAR_QUMOND_MPI_FFT == 1 && $RAR_QUMOND_FFT_PRECOND == 1 && $I_MPI_FABRICS == shm:ofi ]]
    exe=$reference
    if [[ $arm == remap_* ]]; then
        exe=$candidate
        export RAR_QUMOND_REGRID_GUESS=1 RAR_QUMOND_REGRID_SECANT=1 RAR_QUMOND_REGRID_GAS_HISTORY=1
    fi
    env | grep '^RAR_' | sort >runtime.txt
    ldd "$exe" >libraries.txt
    if grep -Fq 'not found' libraries.txt; then false; fi
    TIMEFORMAT='%3R'
    { time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
        --output=rank_%t.log --error=rank_%t.log bash -c '
            mask=$(sed -n "s/^Cpus_allowed_list:[[:space:]]*//p" /proc/self/status)
            printf "G451_REMAP_CPU_PLACEMENT_V1 %s %s %s\n" "$(hostname -s)" "$SLURM_PROCID" "$mask"
            exec "$@"
        ' replay "$exe" effective.nml </dev/null; } >launcher.log 2>timing.txt
    shopt -s nullglob
    outputs=(output_[0-9]*); backups=(backup_*); logs=(rank_*.log)
    [[ "${outputs[*]}" == output_00006 && ${#backups[@]} == 0 && ${#logs[@]} == 64 ]]
    test "$checkpoint" -ef "$prior/$checkpoint"
    grep -Fq 'RAR_QUMOND_FFT_PRECOND_V1' rank_0.log
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "${logs[@]}"; then
        false
    fi
    sha256sum "${logs[@]}" launcher.log timing.txt runtime.txt libraries.txt >logs.sha256
)
done
py g451_q29_remap.py measure >comparison.json
sha256sum --strict --status -c inputs.sha256 parents.sha256 binaries.sha256 settings.sha256 writer.sha256 unchanged.sha256
stat -Lc '%d %i %s %y %z' "$prior/$checkpoint" >checkpoint_identity.after
cmp checkpoint_identity.before checkpoint_identity.after
sha256sum inputs.sha256 parents.sha256 writer.sha256 settings.sha256 compiler.txt compile.txt link.txt \
    binaries.sha256 hosts.txt checkpoint_identity.{before,after} claimed/jobid */logs.sha256 comparison.json >artifacts.sha256
echo G451_Q29_REMAP_VERIFIED >COMPLETE
