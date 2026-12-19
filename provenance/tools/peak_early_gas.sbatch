#!/bin/bash
#SBATCH --job-name=rar-gas-flags
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_early_gas_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_early_gas_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_early_gas.sbatch")
root=$base/analysis/peak_early_gas_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'echo "Failure on line $LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:tests/test_rar_early_gas.f90" >probe.f90
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 1073741824
echo "Two synthetic grid blocks. No evolution, ICs, dumps or backup. Budget 1 GiB, free bytes $free" >policy.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_DYNAMIC=FALSE OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for key in ${!RAR_@};do unset "$key";done
module -t list >modules.txt 2>&1
for n in 18 19;do
    if [[ $n == 18 ]];then
        build=$base/builds/peak_morton_1791552
        grep -Fxq WIDE_BUILD_VERIFIED "$build/COMPLETE"
    else
        build=$base/builds/peak_dual_birth_1791551
        grep -Fxq DUAL_BIRTH_BUILD_VERIFIED "$build/COMPLETE"
        cp "$build/birth.log" .
    fi
    (cd "$build";grep -Fxq d7a1072f72438a16ad80f17bbeb17616b4fe2b9f revision.txt
     sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
    sha256sum "$build"/{artifacts.sha256,objects.sha256,source/bin/ramses_final3d} >>inputs.sha256
    grep -F ' -o flag_utils.kjhan.o' "$build/make.log" |grep -F -- "-DNVAR=$n " >"flags$n.txt"
    # Use the exact object list from the corresponding successful link.
    read -ra link < <(grep ' -o test_qumond_fixed_epoch ' "$build/epoch0.log")
    objects=()
    for x in "${link[@]:2}";do
        [[ $x != test_qumond_fixed_epoch.o ]] || break
        [[ $x =~ ^[a-zA-Z0-9_.-]+\.o$ ]]
        objects+=("$build/source/bin/$x")
    done
    [[ $x == test_qumond_fixed_epoch.o ]]
    mpiifx -qopenmp -check all -traceback -I"$build/source/bin" probe.f90 "${objects[@]}" -o "check$n" \
        -L/home/kjhan/local/hdf5/lib -lhdf5_fortran -lhdf5 -lz -L/home/kjhan/local/lib -lfftw3_mpi -lfftw3_omp -lfftw3 -lm
    srun --mpi=pmi2 --cpu-bind=cores "./check$n" >"run$n.log"
    grep -Fxq "PASS early gas refinement NVAR=$n new=3 preserved=1" "run$n.log"
done
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch probe.f90 *.txt *.log inputs.sha256 >artifacts.sha256
echo EARLY_GAS_FLAGS_VERIFIED >COMPLETE
