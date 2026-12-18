#!/bin/bash
#SBATCH --job-name=rar-dd52-native
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_native_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_native_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_native.sbatch")
build=$base/builds/peak_morton_1775113
(cd "$build";grep -Fxq WIDE_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
out=$base/analysis/ddo52_native_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/ddo52_native.f90" > native.f90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_FFT_PRECOND=1
bin=$build/source/bin
mpiifx -qopenmp -fpp -I"$bin" -I"$build/source/patch/lagRamses" -DMORTON128 -DQUADHILBERT -check bounds -O1 -c native.f90
read -ra args < <(grep ' -o test_qumond_fixed_epoch ' "$build/epoch0.log")
for i in "${!args[@]}";do
 case "${args[i]}" in
 test_qumond_fixed_epoch.o) args[i]=native.o;;
 test_qumond_fixed_epoch) args[i]=native;;
 *.o) args[i]="$bin/${args[i]}";;
 esac
done
test "${args[0]}" = mpiifx
src=$build/source/patch/lagRamses
cmp "$src/qumond_composite.f90" <(git -C "$repo" show "$rev:patch/lagRamses/qumond_composite.f90")
"${args[@]}"
for f in ddo52_native ddo52_amr_extent qumond_remap_fft qumond_remap_source paired_composite;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
for name in natural robust;do
    f=${name}_disc_map_code.dat.gz
    git -C "$repo" show "$rev:provenance/results/ddo52_disc_map_20261203/$f" > "$f"
done
for n in 128 256 512;do
    git -C "$repo" show "$rev:provenance/results/ddo52_amr_dense_1753877/extent$n.json" > "extent$n.json"
done
sha256sum native.f90 native *.py *.gz extent*.json "$build"/{objects.sha256,epoch0.log} > inputs.sha256
for arg in "" --verify --native;do
    /home/kjhan/miniconda3/bin/python -B ddo52_native.py $arg --dense >> measures.txt
done
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 measures.txt native*.json > artifacts.sha256
echo DDO52_FIELDS > COMPLETE
