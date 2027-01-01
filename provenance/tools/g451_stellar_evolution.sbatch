#!/bin/bash
#SBATCH --job-name=rar-g451-sf-evolution
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_stellar_evolution_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_stellar_evolution_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
out=$2
[[ $# == 2 && $rev =~ ^[0-9a-f]{40}$ && $out == "$base"/runs/g451_stellar_evolution_???????? ]]
[[ $SLURM_NTASKS == 4 && $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 2048 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
src=$base/runs/g451_qbh_start_iAMkSz6a
baseline=$base/analysis/g451_birth_sync_1916390
draws=$base/analysis/g451_stellar_draws_1919376
show(){ git -C "$repo" show "$rev:$1"; }
cd "$out"
test "$out" = "$(pwd -P)"
cmp "$0" <(show provenance/tools/g451_stellar_evolution.sbatch)
mkdir claimed
echo "$SLURM_JOB_ID" >claimed/id
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cat >parents.sha256 <<EOF
ffed9be4578a10242f39dc696b91a6dc2db1d9ca9a9421a1979af89c90bc85fc  $src/inputs.sha256
179283bc21d93ed9175ab618daa777a2444ef4a298321548b75b7d3fa7647db7  $baseline/artifacts.sha256
68cb32dbbec0f8b112d17df1811b3c743c9add30d9ac3432cedf1b8f05a33791  $baseline/link.txt
c5e005ad42047dcdd12ce93b9b5fa64b5fbbf7a42bac8bdb107a0efcf7af15dd  $draws/artifacts.sha256
e3b79988628c78d37ec7a9bcce8d80cce63bedd56d3c1777a67634bda82ace75  $draws/q/star_formation.kjhan.o
141de52797318a506881ed8ff755f5c1b97d3d15814b6ca6a18c95ea968ca334  $baseline/runtime.sh
EOF
sha256sum --strict --status -c parents.sha256
(cd "$src"; sha256sum --strict --status -c inputs.sha256)
(cd "$draws"; sha256sum --strict --status -c artifacts.sha256 source.sha256 parents.sha256)
(cd "$baseline"; sha256sum --strict --status -c artifacts.sha256 candidate.sha256
 cd source/bin; sha256sum --strict --status -c "$baseline/unchanged_objects.sha256")
cmp "$draws/patch/lagRamses/rar_stellar_seed.inc" <(show patch/lagRamses/rar_stellar_seed.inc)
cmp "$draws/patch/lagRamses/star_formation.kjhan.f90" <(show patch/lagRamses/star_formation.kjhan.f90)
for arm in continuous reference; do
    cmp "$arm/effective.nml" "$src/$arm/effective.nml"
    test ! -L "$arm"
done
cmp <(sed 's/^ foutput=4$/ foutput=8/' continuous/effective.nml) "$baseline/reused/effective.nml"
for data in ic3 ic4 ic5 ssp; do
    test "$src/$data" -ef "$baseline/$data"
    ln -s "$src/$data" .
done
for arm in continuous reference; do ln -s "$src/ssp" "$arm/"; done
ln -s "$baseline/reused" original
cp "$baseline/runtime.sh" "$src/cooling.sh" .
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
model=q
source runtime.sh
unset RAR_QUMOND_SECANT_GUESS
export RAR_QUMOND_EVOLVE_DT=0.05 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_SINK_SITE_LEDGER=1
env | grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
cmp <(grep -E '^(RAR_|PHASE0_)' runtime.txt) <(sed "s|$baseline/|$out/|g" "$baseline/runtime.txt" |grep -E '^(RAR_|PHASE0_)')
mpiifx --version >compiler.txt
cmp compiler.txt "$draws/compiler.txt"
read -ra spec <"$baseline/link.txt"
link=()
for arg in "${spec[@]}"; do
    case "$arg" in
        star_formation.kjhan.o) link+=("$draws/q/$arg") ;;
        *.o) link+=("$baseline/source/bin/$arg") ;;
        *) link+=("$arg") ;;
    esac
done
printf '%s\n' "${link[@]}" >link.txt
grep -Fxq "$draws/q/star_formation.kjhan.o" link.txt
"${link[@]}" >link.log 2>&1
for file in g451_stellar_evolution.py g451_stellar_ranks.py g451_repack.py g451_hilbert.py astra_sequential_seed_restart.py; do
    show "provenance/tools/$file" >"$file"
done
show patch/cuRamses/hilbert.f90 >hilbert.f90
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 2*1024**3 ))
cat >policy.txt <<EOF
Short QUMOND source evolution. Four ranks, one thread each. No change to the G451 zoom.
$out/continuous/effective.nml has foutput=4 at steps 4 and 8.
$out/reference/effective.nml resumes step 4 with foutput=8 and writes step 8.
Both use noutput=1, unreachable aout=1.1 and tout=1e100, fbackup=1000000000.
Three dumps of about 52 MiB each, total 156 MiB. No backups. Free bytes $free.
EOF
cat policy.txt
sha256sum job.sbatch revision.txt claimed/id runtime.sh cooling.sh *.py hilbert.f90 runtime.txt \
    compiler.txt link.txt ramses_final3d policy.txt {continuous,reference}/effective.nml >inputs.sha256
python_test(){ env -u LD_LIBRARY_PATH -u PYTHONHOME -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB "$@"; }
for arm in continuous reference; do
    (
        cd "$arm"
        if [[ $arm == reference ]]; then
            ln -s ../continuous/output_00001 .
            export RAR_HDF5_PRESERVE_HILBERT=1
        fi
        srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --distribution=block:block \
            --output=rank_%t.log --error=rank_%t.log ../ramses_final3d effective.nml </dev/null >launcher.log 2>&1
        bash ../cooling.sh . 4
        shopt -s nullglob
        dumps=(output_*); backups=(backup_*); logs=(rank_*.log)
        [[ ${dumps[*]} == 'output_00001 output_00002' && ${#backups[@]} == 0 && ${#logs[@]} == 4 ]]
        for i in 1 2; do
            grep -Fxq "0000$i" "output_0000$i/COMPLETE"
            test -s "output_0000$i/data_0000$i.h5"
        done
        for marker in 'Run completed' RAR_QUMOND_FFT_PRECOND_V1 RAR_BIRTH_MASK RAR_QUMOND_EVOLVE_END_V1; do
            grep -Fq "$marker" rank_0.log
        done
        if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|godunov\+sync lev=|MPI_ABORT|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log; then exit 1; fi
        if [[ $arm == reference ]]; then
            grep -Fq STELLAR_SOURCE_RESTART_IDENTITY_PASS rank_0.log
            grep -Fq 'AGN checkpoint ledger restored: sinks=' rank_0.log
        fi
    )
done
python_test astra_sequential_seed_restart.py reference >restart.json
python_test g451_stellar_evolution.py
sha256sum --strict --status -c inputs.sha256 parents.sha256
targets=(continuous/output_00001 continuous/output_00002 reference/output_00002)
for dir in "${targets[@]}"; do
    [[ -d $dir && ! -L $dir ]]
    sha256sum "$dir"/* >>snapshots.sha256
    stat -c '%n %s' "$dir"/* >>cleanup.txt
done
test -L reference/output_00001
unlink reference/output_00001
for dir in "${targets[@]}"; do
    for file in "$dir"/*; do [[ -f $file && ! -L $file ]]; unlink "$file"; done
    rmdir "$dir"
done
sha256sum inputs.sha256 parents.sha256 {continuous,reference}/rank_*.log \
    restart.json original.json continuous.json reference.json result.json snapshots.sha256 cleanup.txt >artifacts.sha256
echo G451_STELLAR_EVOLUTION_VERIFIED >COMPLETE
