#!/bin/bash
#SBATCH --job-name=rar-g451-live-remap
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:10:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_live_remap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_live_remap_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
release=$base/builds/g451_l13_q_birth_sync_1916390
objects=$base/analysis/g451_birth_sync_1916390
input=$base/runs/astra_sequential_seed_run_1781748
py=/home/kjhan/miniconda3/bin/python
source_file=patch/lagRamses/qumond_composite_runtime.f90
rev=$1
out=$2
[[ $# == 2 && $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_live_remap.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base" | tail -1)
((free > 2*1024**3))
(cd "$release"; sha256sum --strict --status -c <(show provenance/tools/g451_l13_q_birth_sync.sha256) parents.sha256)
(cd "$objects"; grep -Fxq G451_QUMOND_BIRTH_SYNC_VERIFIED COMPLETE
 sha256sum --strict --status -c candidate.sha256 namelists.sha256)
(cd "$input"; grep -Fxq SEQUENTIAL_SEED_RESTART_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256)
cmp "$release/ramses_final3d" "$objects/source/bin/ramses_final3d"
if [[ $out == stage ]]; then
    out=$(mktemp -d "$base/analysis/g451_live_remap_XXXXXXXX")
    cd "$out"
    trap 'echo "$LINENO" >STAGE_FAILED' ERR
    cp "$0" job.sbatch
    echo "$rev" >revision.txt
    echo "695ab893882cfa72d9dbd3300d0e8abe763b91710dd3b82480276992de5b2e3b  $objects/reused/effective.nml" | sha256sum --strict --status -c -
    echo "141de52797318a506881ed8ff755f5c1b97d3d15814b6ca6a18c95ea968ca334  $objects/runtime.sh" | sha256sum --strict --status -c -
    git -C "$repo" diff --full-index 057190887c8c7136747de8c7921b309fee187268 e4532378abb3bf406c91f917555967034d1e86bf -- "$source_file" >remap.patch
    patch --batch --fuzz=0 -o candidate.f90 "$objects/source/$source_file" <remap.patch
    echo '44ddbb926e5c6c2e2c770c4f84339779604cf3d501d76fc0835f467639434300  candidate.f90' | sha256sum --strict --status -c -
    cp "$objects/runtime.sh" .
    mkdir reference remap
    ln -s "$input/"{ic3,ic4,ic5,ssp} .
    for arm in reference remap; do
        sed 's/^ foutput=8$/ foutput=1000000000/' "$objects/reused/effective.nml" >"$arm/effective.nml"
        for rule in noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 nstepmax=8 nrestart=0 \
            hydro=.true. cosmo=.true. pic=.true. poisson=.true. use_fftw=.true. use_mond=.true. ngridtot=120000 \
            cooling=.true. haardt_madau=.true. metal=.true. sink_AGN=.true. create_sinks=.true. eps_star=0.3 \
            rt=.false. dust_mass_enabled=.false. "radiation_transport='none'" abort_on_mg_nonconvergence=.true.; do
            grep -Fxq " $rule" "$arm/effective.nml"
        done
    done
    cmp reference/effective.nml remap/effective.nml
    show provenance/tools/test_g451_live_remap.py >test_g451_live_remap.py
    show provenance/tools/g451_live_remap.py >g451_live_remap.py
    for f in check_grafic_zoom_reader check_qumond_cosmo_step; do show tests/$f.py >"$f.py"; done
    {
        realpath {reference,remap}/effective.nml
        echo "Small eight-step MPI hydro test with stellar and AGN feedback, enrichment, cooling and heating."
        echo "Dust and radiation transport disabled. LLF, four ranks, levels 3 to 10, elevated stellar efficiency."
        echo "One unreachable output per arm at a=1.1 and t=1e100. foutput=fbackup=1e9."
        echo "No dumps or backups. Zero snapshot bytes. Temporary cell and particle tables plus build and logs within 2 GiB."
        echo "Free bytes $free. Only the Poisson starting vectors change between arms."
    } >policy.txt
    sha256sum "$objects/"{compiler.txt,qumond_composite_runtime.compile,link.txt,unchanged_objects.sha256,candidate.sha256,source/patch/lagRamses/amr_index.h} \
        "$release/ramses_final3d" "$input/inputs.sha256" >parents.sha256
    sha256sum parents.sha256 reference/effective.nml remap/effective.nml *.py job.sbatch candidate.f90 remap.patch \
        policy.txt revision.txt runtime.sh >inputs.sha256
    cat policy.txt
    echo "$out"
    exit 0
fi

[[ $out =~ ^/gpfs/kjhan/RAR_QUMOND/analysis/g451_live_remap_[A-Za-z0-9]{8}$ &&
   $SLURM_NTASKS == 4 && $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 4096 ]]
cd "$out"
test "$out" = "$(pwd -P)"
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
echo "$SLURM_JOB_ID" >claimed/job
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
sha256sum --strict --status -c inputs.sha256 parents.sha256
for f in ssp ic3 ic4 ic5; do test "$f" -ef "$input/$f"; done
cat policy.txt
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
"$py" -sB -m unittest -v test_g451_live_remap >tests.txt 2>&1
model=q
source runtime.sh
mkdir -p source/bin source/patch/lagRamses
cp "$objects/source/bin/"*.{o,mod} source/bin/
cp "$objects/source/patch/lagRamses/amr_index.h" source/patch/lagRamses/
cp candidate.f90 "source/$source_file"
mpiifx --version >compiler.txt
cmp compiler.txt "$objects/compiler.txt"
read -ra compile <"$objects/qumond_composite_runtime.compile"
read -ra link <"$objects/link.txt"
(cd source/bin; sha256sum --strict --status -c "$objects/unchanged_objects.sha256"
 "${compile[@]}"; "${link[@]}"
 sha256sum --strict --status -c "$objects/unchanged_objects.sha256") >build.log 2>&1 || { cat build.log >&2; exit 1; }
sha256sum source/bin/{ramses_final3d,qumond_composite_runtime.o,qumond_composite_runtime.mod} >binary.sha256
export RAR_QUMOND_EVOLVE_DT=0.05 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
export RAR_SINK_ACCRETION_LEDGER=1 RAR_SINK_SITE_LEDGER=1 RAR_QUMOND_COMPOSITE_EXPORT=1
[[ $RAR_QUMOND_SECANT_GUESS == 1 ]]
for arm in reference remap; do
(
    cd "$arm"
    binary=$release/ramses_final3d
    if [[ $arm == remap ]]; then
        binary=$out/source/bin/ramses_final3d
        export RAR_QUMOND_REGRID_GUESS=1 RAR_QUMOND_REGRID_SECANT=1 RAR_QUMOND_REGRID_GAS_HISTORY=1
    fi
    env | grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
    srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --distribution=block:block \
        --output=rank_%t.log --error=rank_%t.log "$binary" effective.nml </dev/null >launcher.log 2>&1
    shopt -s nullglob
    logs=(rank_*.log); dumps=(output_* backup_*)
    [[ ${#logs[@]} == 4 && ${#dumps[@]} == 0 ]]
    for marker in 'Run completed' RAR_QUMOND_FFT_PRECOND_V1 RAR_QUMOND_EVOLVE_END_V1; do grep -Fq "$marker" rank_0.log; done
    if grep -Eiq 'failed to converge|did not converge|NaN/Inf detected|ERROR:|FATAL:|MPI_ABORT|neg_cells= *[1-9]|godunov[+]sync lev=|Too many iterations in solve_cooling' rank_*.log; then exit 1; fi
)
done
env -u LD_LIBRARY_PATH -u PYTHONHOME -u PYTHONPATH -u PYTHONOPTIMIZE "$py" -sB g451_live_remap.py >comparison.json
sha256sum --strict --status -c inputs.sha256 parents.sha256 binary.sha256
mapfile -t exports <exports.txt
[[ ${#exports[@]} == 408 ]]
for f in "${exports[@]}"; do
    [[ $f =~ ^(reference|remap)/(composite_epoch_|particles_epoch_|sinks_epoch_|gas_regrid_)[a-z0-9_]+\.tsv$ &&
       -f $f && ! -L $f ]]
done
sha256sum "${exports[@]}" >exports.sha256
sha256sum tests.txt inputs.sha256 binary.sha256 comparison.json exports.sha256 exports.txt {reference,remap}/{runtime.txt,rank_*.log} >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
if grep -Fq '"review_required": true' comparison.json; then
    echo G451_LIVE_REMAP_REVIEW >REVIEW
    exit 0
fi
grep -Fq '"review_required": false' comparison.json
# Delete only the enumerated scratch tables from these two verified trials.
for f in "${exports[@]}"; do unlink "$f"; done
echo G451_LIVE_REMAP_MEASURED >COMPLETE
