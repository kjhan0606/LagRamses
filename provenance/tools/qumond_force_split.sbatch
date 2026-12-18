#!/bin/bash
#SBATCH --job-name=rar-force-split
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_force_split_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_force_split_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_force_split.sbatch")
build=$base/builds/peak_morton_1775113
(cd "$build";grep -Fxq WIDE_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
out=$base/analysis/qumond_force_split_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:tests/test_qumond_fixed_epoch.f90" > split.f90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_FFT_PRECOND=1
bin=$build/source/bin
sha256sum split.f90 "$build"/{objects.sha256,epoch0.log} > inputs.sha256
mpiifx -qopenmp -fpp -I"$bin" -I"$build/source/patch/lagRamses" -DNDIM=3 -DNPRE=8 -DUSE_FFTW -DMORTON128 -DQUADHILBERT -check bounds -O1 -c split.f90
read -ra args < <(grep ' -o test_qumond_fixed_epoch ' "$build/epoch0.log")
for i in "${!args[@]}";do
 case "${args[i]}" in
 test_qumond_fixed_epoch.o) args[i]=split.o;;
 test_qumond_fixed_epoch) args[i]=split;;
 *.o) args[i]="$bin/${args[i]}";;
 esac
done
test "${args[0]}" = mpiifx
"${args[@]}"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1
export RAR_QUMOND_COMPOSITE_EVOLVE=0 RAR_QUMOND_STELLAR_SOURCES=0 RAR_QUMOND_SINK_SOURCES=0
export RAR_QUMOND_COMPOSITE_EXPORT=0 RAR_QUMOND_COMPOSITE_CONTINUUM=0
echo 'Frozen analytic density test only. No IC, simulation, dumps or backups.' > policy.txt
for level in 3 4 5;do
    options=()
    if [[ $level != 3 ]];then options=("$level");fi
    RAR_TEST_FORCE_SPLIT=1 ./split "${options[@]}" > "$level.log" 2>&1
    grep -Fxq 'PASS fixed-epoch QUMOND interface regression' "$level.log"
    test "$(grep -c '^UNIFORM_CHECK ' "$level.log")" = 6
    grep -E '^(FORCE_SPLIT|ZERO_REGION) ' "$level.log" >> measures.txt
done
awk '$4<=6 {count[$2,$3]++} END {if(length(count)!=6)exit 1;for(i in count)if(count[i]!=6)exit 1}' measures.txt
grep '^three levels:' 3.log 4.log -h > current.txt
grep '^three levels:' "$build/epoch1.log" > baseline.txt
diff -u baseline.txt current.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt split.f90 inputs.sha256 policy.txt 3.log 4.log 5.log measures.txt current.txt baseline.txt > artifacts.sha256
echo FORCE_SPLIT_VERIFIED > COMPLETE
