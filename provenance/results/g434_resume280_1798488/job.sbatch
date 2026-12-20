#!/bin/bash
#SBATCH --job-name=rar-g434-r280-b
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=3G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_resume280_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_resume280_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
gate=$base/runs/qumond_g434_sources_1765640
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_resume280_build.sbatch)
root=$base/builds/g434_resume280_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
test "$(df -Pk . | awk 'NR==2 {print $4}')" -gt 2097152
echo 'MPI restart link fixture only, 2 GiB budget. No evolution, dumps or backups.' >policy.txt
proof=$base/builds/g434_mask_replay_1798451
probe=$base/builds/g434_expansion_1796094
cmp "$proof/artifacts.sha256" <(show results/g434_mask_replay_1798451/artifacts.sha256)
cmp "$probe/artifacts.sha256" <(show results/g434_expansion_1796094/artifacts.sha256)
(cd "$proof";grep -Fxq G434_MASK_REPLAY_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$probe";grep -Fxq G434_EXPANSION_FIXTURE_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$proof"/{centres.txt,restore.f90} .
cmp restore.f90 <(show tools/g434_mask_restore.f90)
show tools/g434_resume280.f90 >resume.f90
show tools/test_g434_resume280.f90 >test.f90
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
sha256sum "$probe"/{expansion.o,expansion_mask.mod,patch.o,work.o,artifacts.sha256} "$proof/artifacts.sha256" "$build"/{reference_objects.sha256,build.log} revision.txt job.sbatch restore.f90 resume.f90 test.f90 centres.txt compiler.txt policy.txt >inputs.sha256
mpiifx -qopenmp -fpp -O1 -check bounds -I"$probe" -I"$base/runs/rar_hilbert_restore_1763964" -I"$bin" -I"$bin/../patch/lagRamses" -c restore.f90 resume.f90 test.f90
read -ra args < <(grep '^mpiifx .* -o ramses_final3d ' "$build/build.log")
test "${args[0]}" = mpiifx
for i in "${!args[@]}"; do
  case "${args[i]}" in
    *.o) if [[ ${args[i]} != /* ]];then args[i]="$build/${args[i]}";fi;;
  esac
done
"${args[@]}"
cmp ramses_final3d "$build/ramses_final3d"
wrap=("$probe"/{expansion,work,patch}.o -Wl,--wrap=set_uold_ -Wl,--wrap=flag_fine_)
"${args[@]}" "${wrap[@]}"
cmp ramses_final3d "$probe/ramses_final3d"
wrap+=(restore.o resume.o -Wl,--wrap=collect_expansion_)
"${args[@]}" "${wrap[@]}"
nm ramses_final3d >symbols.txt
grep -q ' T __wrap_collect_expansion_$' symbols.txt
main=0
for i in "${!args[@]}";do
  case "${args[i]}" in
    */ramses.o) args[i]=test.o;main=$((main+1));;
    ramses_final3d) args[i]=fixture;;
  esac
done
test "$main" = 1
"${args[@]}" "${wrap[@]}"
srun --mpi=pmi2 --ntasks=16 --cpu-bind=cores --output='rank_%t.log' --error='rank_%t.log' ./fixture
for r in {0..15};do
    awk -v r=$((r+1)) '
       /^G434_RESTORE_V1 /{if ($2!=280 || $3!=r || $4!=18 || n || restored++) exit 1}
       /^G434_SAMPLE_V1 /{if (restored!=1 || $2!=280+n || $3!=r || $4!=0 || $5!=0 || $6!=18)exit 1;n++}
       /^G434_RESUME_TEST_OK /{if ($2!=r || n!=4)exit 1;ok++}
       END{if (restored!=1 || n!=4 || ok!=1)exit 1}
    ' "rank_$r.log"
done
cat rank_*.log >test.log
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt policy.txt job.sbatch compiler.txt restore.f90 resume.f90 test.f90 centres.txt test.log ramses_final3d >artifacts.sha256
echo G434_RESUME280_MPI_FIXTURE_VERIFIED >COMPLETE
