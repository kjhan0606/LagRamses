#!/bin/bash
#SBATCH --job-name=rar-parent-reader
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_parent_reader_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_parent_reader_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
archive=$base/initial_conditions/qumond_lcdm_grafic_z49_n256_1260246
root=$base/analysis/qumond_parent_reader_${SLURM_JOB_ID:?}
revision=${1:?full revision}
test "$#" -eq 1
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_parent_reader.sbatch")
grep -Fxq GRAFIC_N256_CONDITIONAL_PAIR_COMPLETE "$archive/COMPLETE"
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 4294967296
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
printf '%s\n' 'reader test only, init_cosmo and init_flow_fine, no adaptive loop or output clocks' \
    'no namelist, no snapshots or backups, expected dump bytes=0, reserve 4 GiB' "free_bytes=$free" > output_policy.txt
git clone --quiet --shared --no-checkout "$repo" source
git -C source checkout --quiet --detach "$revision"
grep -E '/ics_(lcdm|qumond)/level_008/ic_(deltab|velb[xyz])$' \
    source/provenance/results/qumond_parent_spectra_1749701/archive.sha256 > archive.sha256
test "$(wc -l < archive.sha256)" -eq 8
sha256sum -c --status archive.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
module list > modules.txt 2>&1
mpiifx --version > compiler.txt
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
source source/provenance/tools/rar_uniform_cpu_build.sh
make -C source/bin -j1 -f Makefile -f ../tests/parent_gas.mk "${args[@]}" test_parent_gas > make.log 2>&1
for unit in init_flow_fine init_time.kjhan; do
    grep -F -- "-c ../patch/lagRamses/$unit.f90" make.log | grep -F -- '-DNPRE=8' | grep -F -- '-DNVAR=18'
done
sha256sum archive.sha256 job.sbatch revision.txt output_policy.txt modules.txt compiler.txt build_options.txt \
    make.log source/bin/test_parent_gas source/tests/{test_parent_gas.f90,parent_gas.mk} \
    source/patch/lagRamses/{init_time.kjhan,init_flow_fine}.f90 > inputs.sha256
for branch in lcdm qumond; do
    mkdir -p "$branch/base"
    for field in deltab velbx velby velbz; do
        target="$archive/ics_$branch/level_008/ic_$field"
        grep -Fqx "$(sha256sum "$target")" archive.sha256
        ln -s "$target" "$branch/base/ic_$field"
    done
    (cd "$branch" && srun --ntasks=1 ../source/bin/test_parent_gas "$branch" 8 > reader.log 2>&1)
    grep -Fq 'IC/namelist omega_b consistent' "$branch/reader.log"
    grep -E "^PARENT_GAS_PASS $branch 16777216 " "$branch/reader.log" >> summary.txt
    if grep -Fq 'Some grid are outside' "$branch/reader.log"; then exit 1; fi
done
test "$(wc -l < summary.txt)" -eq 2
test -z "$(find lcdm qumond -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
sha256sum -c --status inputs.sha256
sha256sum -c --status archive.sha256
sha256sum inputs.sha256 summary.txt {lcdm,qumond}/reader.log > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo PARENT_GAS_VERIFIED > COMPLETE
