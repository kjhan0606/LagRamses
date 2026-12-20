#!/bin/bash
#SBATCH --job-name=rar-g434-work-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_work_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_work_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
gate=$base/runs/lcdm_g434_fullphysics_preflight_1767663
rev=$1
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g434_work_build.sbatch)
root=$base/builds/g434_work_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
test "$(df -Pk . | awk 'NR==2 {print $4}')" -gt 2097152
echo "Isolated link and two manufactured cells. No RAMSES evolution, snapshots or backups." >policy.txt
cp "$gate/executable_revision.txt" .
show g434_work.f90 > work.f90
show test_g434_work.f90 > fixture.f90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
for key in ${!RAR_@}; do unset "$key"; done
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
build=$base/builds/g434_sink_popiii_1767659
donor=$base/builds/qumond_g434_fft_1764118
bin=$base/builds/paired_fft_1760792/source/bin
(cd "$build"
 grep -Fxq SINK_POPIII_BUILD_AND_UNIT_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256
 cmp revision.txt "$root/executable_revision.txt"
 cmp ramses_final3d "$gate/ramses_final3d")
(cd "$donor";sha256sum --strict --status -c artifacts.sha256 reference_objects.sha256)
mpiifx --version > compiler.txt
cmp compiler.txt "$build/compiler.txt"
mpiifx -qopenmp -fpp -O1 -check bounds -I"$base/runs/rar_hilbert_restore_1763964" -I"$bin" -I"$build/patch/lagRamses" -c work.f90 fixture.f90
# Recreate the uninstrumented executable before adding the passive wrapper.
read -ra args < <(grep '^mpiifx .* -o ramses_final3d ' "$build/build.log")
test "${args[0]}" = mpiifx
for i in "${!args[@]}"; do
  case "${args[i]}" in
    *.o) if [[ ${args[i]} != /* ]];then args[i]="$build/${args[i]}";fi;;
  esac
done
"${args[@]}"
cmp ramses_final3d "$build/ramses_final3d"
sha256sum ramses_final3d > original.sha256
"${args[@]}" work.o -Wl,--wrap=set_uold_
nm ramses_final3d > symbols.txt
grep -q ' T __wrap_set_uold_$' symbols.txt
sha256sum work.f90 work.o compiler.txt original.sha256 ramses_final3d "$build"/{artifacts.sha256,build.log} >> inputs.sha256
test -s original.sha256
main=0
for i in "${!args[@]}";do
  case "${args[i]}" in
    */ramses.o) args[i]=fixture.o;main=$((main+1));;
    ramses_final3d) args[i]=fixture;;
  esac
done
test "$main" = 1
"${args[@]}" work.o -Wl,--wrap=set_uold_
./fixture > test.log
grep -q NATIVE_VALUES_UNCHANGED test.log
awk '/G434_WORK_V1/{
 if(NF!=21 || $2!=0 || $3!=8 || $4!=1 || $5!=++n || $6!=1)exit 1
 if(n==1 && ($7!=1 || $8!=0 || $9!=1 || $10!=0 || $11!=1 || $12!=-0.125 || $13!=0.875))exit 1
 if(n==2 && ($7!=0 || $8!=1 || $9!=0 || $10!=1 || $11!=0 || $12!=0.125 || $13!=-0.875))exit 1
 if($12!=$14 || $20!=0 || $21!=0)exit 1
}END{if(n!=2)exit 1}' test.log
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch executable_revision.txt policy.txt inputs.sha256 test.log fixture.f90 > artifacts.sha256
echo G434_WORK_FIXTURE_VERIFIED > COMPLETE
