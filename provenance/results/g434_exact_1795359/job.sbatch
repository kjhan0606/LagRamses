#!/bin/bash
#SBATCH --job-name=rar-g434-exact
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_exact_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_exact_%j.err
set -Eeuo pipefail
umask 077
module purge
ulimit -s unlimited
ulimit -c 0
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_exact.sbatch)
out=$base/analysis/g434_exact_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Evolve a smooth gas test to the same time at four resolutions. No evolution or dumps. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show results/g434_local_1794924/faces.csv >faces.csv
show results/g434_thermal_1794952/cell.csv >cell.csv
show results/g434_expand_1795351/site.txt >site.txt
show results/g434_expand_1795351/expansion.csv >first.csv
show tools/g434_qwork.py >g434_qwork.py
show tools/g434_exact.py >g434_exact.py
sha256sum *.py *.csv site.txt >inputs.sha256
show tools/g434_exact.f90 >driver.f90
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_STACKSIZE=128M
build=$base/builds/qumond_g434_fft_1764118
bin=$base/builds/paired_fft_1760792/source/bin
(cd "$build"; sha256sum --strict --status -c artifacts.sha256 reference_objects.sha256)
mpiifx --version >compiler.txt
cmp compiler.txt "$build/compiler.txt"
mpiifx -qopenmp -fpp -O1 -check bounds -I"$base/runs/rar_hilbert_restore_1763964" -I"$bin" -I"$bin/../patch/lagRamses" -c driver.f90
read -ra args < <(grep '^mpiifx .* -o ramses_final3d ' "$build/build.log")
test "${args[0]}" = mpiifx
for i in "${!args[@]}"; do
    case "${args[i]}" in
        *.o) if [[ ${args[i]} != /* ]];then args[i]="$build/${args[i]}";fi;;
    esac
done
"${args[@]}"
cmp ramses_final3d "$build/ramses_final3d"
main=0
for i in "${!args[@]}";do
  case "${args[i]}" in
    */ramses.o) args[i]=driver.o;main=$((main+1));;
    ramses_final3d) args[i]=driver;;
  esac
done
test "$main" = 1
"${args[@]}"
sha256sum driver "$build"/{artifacts.sha256,reference_objects.sha256,build.log} >>inputs.sha256
unset RAR_SLOPE_COUNTS
/home/kjhan/miniconda3/bin/python -IsB g434_exact.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 driver.f90 g434_exact.py fixed.csv states.txt cases.txt >artifacts.sha256
echo G434_FIXED_TIME_EXPANSION_ONLY >COMPLETE
