#!/bin/bash
#SBATCH --job-name=rar-g434-patch-b
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_patch_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_patch_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
gate=$base/runs/qumond_g434_sources_1765640
rev=$1
mode=${2:-fixed}
case "$mode" in
    fixed) probe=g434_patch ;;
    expansion) probe=g434_expansion ;;
    *) exit 2 ;;
esac
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g434_patch_build.sbatch)
root=$base/builds/${probe}_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
test "$(df -Pk . | awk 'NR==2 {print $4}')" -gt 2097152
echo "Isolated link and manufactured patch. No RAMSES evolution, snapshots or backups." >policy.txt
cp "$gate/revision.txt" executable_revision.txt
show g434_qwork.f90 > work.f90
show g434_track.patch > track.patch
patch --batch --fuzz=0 work.f90 <track.patch
sed -i '/^  hits=0$/i\  if(nstep_coarse>=276.and.(lev==12.or.lev==13))call patch_observe(lev)' work.f90
grep -Fq 'call patch_observe(lev)' work.f90
show g434_patch.f90 > patch.f90
show test_g434_patch.f90 > fixture.f90
extra=()
object=()
if [[ $mode == expansion ]];then
    show g434_expansion.f90 > expansion.f90
    sed -i '/^  hits=0$/i\  if(nstep_coarse>=276.and.lev==12)call collect_expansion()' work.f90
    grep -Fq 'call collect_expansion()' work.f90
    extra=(-DEXPANSION_MASK_TEST expansion.f90)
    object=(expansion.o)
fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
for key in ${!RAR_@}; do unset "$key"; done
build=$base/builds/qumond_g434_fft_1764118
bin=$base/builds/paired_fft_1760792/source/bin
(cd "$build"
 grep -Fxq G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 reference_objects.sha256
 cmp ramses_final3d "$gate/ramses_final3d")
mpiifx --version > compiler.txt
cmp compiler.txt "$build/compiler.txt"
mpiifx -qopenmp -fpp -O1 -check bounds -I"$base/runs/rar_hilbert_restore_1763964" -I"$bin" -I"$bin/../patch/lagRamses" -c "${extra[@]}" work.f90 patch.f90 fixture.f90
# Recreate the uninstrumented executable before adding the diagnostic wrappers.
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
"${args[@]}" "${object[@]}" work.o patch.o -Wl,--wrap=set_uold_ -Wl,--wrap=flag_fine_
nm ramses_final3d > symbols.txt
grep -q ' T __wrap_set_uold_$' symbols.txt
grep -q ' T __wrap_flag_fine_$' symbols.txt
files=()
if [[ $mode == expansion ]];then
    grep -q ' T collect_expansion_ patch.f90 work.f90 work.o compiler.txt original.sha256 ramses_final3d "$build"/{artifacts.sha256,build.log} >> inputs.sha256
test -s original.sha256
main=0
for i in "${!args[@]}";do
  case "${args[i]}" in
    */ramses.o) args[i]=fixture.o;main=$((main+1));;
    ramses_final3d) args[i]=fixture;;
  esac
done
test "$main" = 1
"${args[@]}" "${object[@]}" work.o patch.o -Wl,--wrap=set_uold_ -Wl,--wrap=flag_fine_
./fixture > test.log
grep -q PATCH_FLAGS_VERIFIED test.log
awk '/^G434_CELL_V1/{
 if(NF!=18 || $3!=13 || int($5/2)!=1920 || int($6/2)!=2036 || int($7/2)!=1914 || seen[$5,$6,$7]++) exit 1
 n++
}END{if(n!=8)exit 1}' test.log
grep -q NATIVE_VALUES_UNCHANGED test.log
awk '/G434_QWORK_V1/{
 if(NF!=39 || $2!=0 || $3!=8 || $4!=1 || $5!=2 || $6!=0 || $7!=1 || $8!=1 || $9!=$10)exit 1
 if($11!=1 || $12!=.498046875 || $16!=2 || $17!=-.125 || $18!=-.125 || $19!=-.125 || $20!=.875 || $21!=0)exit 1
 n++
}END{if(n!=1)exit 1}' test.log
awk '/^G434_TRACK_V1/{
 if(NF!=18 || $2!=0 || $3!=8 || $4!=1 || $5!=127 || $6!=127 || $7!=127)exit 1
 if($9!=1 || $10!=2 || $13!=4 || $14!=1 || $15!=1 || $18!=.375)exit 1
 n++
}END{if(n!=1)exit 1}' test.log
sha256sum --strict --status -c inputs.sha256
sha256sum "${files[@]}" revision.txt job.sbatch executable_revision.txt policy.txt inputs.sha256 test.log fixture.f90 track.patch work.f90 patch.f90 original.sha256 compiler.txt > artifacts.sha256
if [[ $mode == expansion ]];then
    grep -q EXPANSION_MASK_VERIFIED test.log
    echo G434_EXPANSION_FIXTURE_VERIFIED > COMPLETE
else
    echo G434_PATCH_FIXTURE_VERIFIED > COMPLETE
fi
 symbols.txt
    sha256sum expansion.f90 expansion.o >inputs.sha256
    files=(expansion.f90)
fi
sha256sum patch.o patch.f90 work.f90 work.o compiler.txt original.sha256 ramses_final3d "$build"/{artifacts.sha256,build.log} >> inputs.sha256
test -s original.sha256
main=0
for i in "${!args[@]}";do
  case "${args[i]}" in
    */ramses.o) args[i]=fixture.o;main=$((main+1));;
    ramses_final3d) args[i]=fixture;;
  esac
done
test "$main" = 1
"${args[@]}" "${object[@]}" work.o patch.o -Wl,--wrap=set_uold_ -Wl,--wrap=flag_fine_
./fixture > test.log
grep -q PATCH_FLAGS_VERIFIED test.log
awk '/^G434_CELL_V1/{
 if(NF!=18 || $3!=13 || int($5/2)!=1920 || int($6/2)!=2036 || int($7/2)!=1914 || seen[$5,$6,$7]++) exit 1
 n++
}END{if(n!=8)exit 1}' test.log
grep -q NATIVE_VALUES_UNCHANGED test.log
awk '/G434_QWORK_V1/{
 if(NF!=39 || $2!=0 || $3!=8 || $4!=1 || $5!=2 || $6!=0 || $7!=1 || $8!=1 || $9!=$10)exit 1
 if($11!=1 || $12!=.498046875 || $16!=2 || $17!=-.125 || $18!=-.125 || $19!=-.125 || $20!=.875 || $21!=0)exit 1
 n++
}END{if(n!=1)exit 1}' test.log
awk '/^G434_TRACK_V1/{
 if(NF!=18 || $2!=0 || $3!=8 || $4!=1 || $5!=127 || $6!=127 || $7!=127)exit 1
 if($9!=1 || $10!=2 || $13!=4 || $14!=1 || $15!=1 || $18!=.375)exit 1
 n++
}END{if(n!=1)exit 1}' test.log
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch executable_revision.txt policy.txt inputs.sha256 test.log fixture.f90 track.patch work.f90 patch.f90 original.sha256 compiler.txt > artifacts.sha256
echo G434_PATCH_FIXTURE_VERIFIED > COMPLETE
