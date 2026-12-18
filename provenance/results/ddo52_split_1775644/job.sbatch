#!/bin/bash
#SBATCH --job-name=rar-dd52-split
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_split_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_split_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_split.sbatch")
build=$base/builds/peak_morton_1775113
(cd "$build";grep -Fxq WIDE_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
out=$base/analysis/ddo52_split_$SLURM_JOB_ID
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
src=$base/analysis/ddo52_native_1775315
(cd "$src"; grep -qx DDO52_FIELDS COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
git -C "$repo" archive "$rev" 'provenance/tools/*.py' provenance/results/ddo52_stellar_source_20261203/summary.json provenance/results/ddo52_force_grid_1630196/resolution_{rings,gaps}.csv | tar xf -
git -C "$repo" show "$rev:provenance/results/ddo52_native_1775315/inputs.sha256" > old.sha256
cmp old.sha256 "$src/inputs.sha256"
cp "$src"/{native,native256.json,native512.json,*.dat.gz} .
grep -E '  (native|.*dat.gz)$' old.sha256 | sha256sum -c -
git -C "$repo" show "$rev:provenance/results/ddo52_native_gap_1775329/native_pairs.csv" > native_pairs.csv
for f in profiles{256,512}.csv gaps{256,512}.csv;do
 git -C "$repo" show "$rev:provenance/results/ddo52_edge_1775604/$f" > "$f"
done
sha256sum native native.f90 *.gz *.json *.csv provenance/tools/*.py job.sbatch revision.txt > inputs.sha256
for arg in --verify --native;do
 /home/kjhan/miniconda3/bin/python -sB provenance/tools/ddo52_split.py "$arg" --dense >> measures.txt
done
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 measures.txt models*.csv rays*.csv > artifacts.sha256
echo DDO52_SPLIT_VERIFIED > COMPLETE
