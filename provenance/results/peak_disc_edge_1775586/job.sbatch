#!/bin/bash
#SBATCH --job-name=rar-disc-edge
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_edge_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_edge_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_disc_edge.sbatch")
build=$base/builds/peak_morton_1775113
(cd "$build";grep -Fxq WIDE_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
out=$base/analysis/peak_disc_edge_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_disc_edge.py" > curves.py
parent=$base/analysis/peak_disc_force_1775299
(cd "$parent";grep -qx DISC_FORCE_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
for f in deep.f90 runtime200.f90 curves.tsv;do
 git -C "$repo" show "$rev:provenance/results/peak_disc_force_1775299/$f" > "$f"
 cmp "$f" "$parent/$f"
done
for l in 19 20 21;do cp "$parent/plane$l.txt" "wide$l.txt";done
sed -i -e '/^          ng=ng+1/i\          if(lev==nlevelmax-1.and.abs(pos(1)-.5d0)>2*sigma)cycle' \
 -e 's/m%level(i)\/=nlevelmax.or./m%level(i)<nlevelmax-1.or./' deep.f90
grep -Fq 'if(lev==nlevelmax-1.and.' deep.f90
grep -Fq 'if(m%level(i)<nlevelmax-1.or.' deep.f90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_FFT_PRECOND=1
bin=$build/source/bin
mpiifx -qopenmp -fpp -I"$bin" -I"$build/source/patch/lagRamses" -DMORTON128 -DQUADHILBERT -check bounds -O1 -c deep.f90
read -ra args < <(grep ' -o test_qumond_fixed_epoch ' "$build/epoch0.log")
for i in "${!args[@]}";do
 case "${args[i]}" in
 test_qumond_fixed_epoch.o) args[i]=deep.o;;
 test_qumond_fixed_epoch) args[i]=deep;;
 qumond_composite_runtime.o) args[i]=runtime.o;;
 *.o) args[i]="$bin/${args[i]}";;
 esac
done
test "${args[0]}" = mpiifx
src=$build/source/patch/lagRamses
sha256sum deep.f90 runtime200.f90 curves.py curves.tsv wide*.txt "$build"/{objects.sha256,epoch0.log} > inputs.sha256
restart=200
 mpiifx -qopenmp -O3 -fpp -I"$bin" -I"$src" -DNVECTOR=32 -DNDIM=3 -DNPRE=8 -DNENER=0 -DNVAR=18 -DSOLVER=hydro -DLONGINT -DQUADHILBERT -DOUTPUT_PARTICLE_POTENTIAL -DMORTON128 -DHDF5 -DUSE_FFTW -DPHASE0_STELLAR_ENRICHMENT -c runtime$restart.f90 -o runtime.o
 "${args[@]}"
for l in 19 20 21;do
 srun --mpi=pmi2 -n1 ./deep "$l" > "$l.log" 2>&1
 grep -q SOLVE "$l.log"
 test -s "plane$l.txt"
done
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB curves.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt deep.f90 runtime200.f90 inputs.sha256 curves.py *.log curves.tsv edge.tsv contrast.tsv > artifacts.sha256
echo DISC_EDGE_MEASURED > COMPLETE
