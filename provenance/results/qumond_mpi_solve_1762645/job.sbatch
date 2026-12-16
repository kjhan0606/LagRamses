#!/bin/bash
#SBATCH --job-name=rar-q-mpi-solve
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_mpi_solve_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_mpi_solve_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_mpi_solve.sbatch")
available=$(df -B1 --output=avail "$base"|tail -1)
test "$available" -gt 2147483648
out=$base/analysis/qumond_mpi_solve_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf 'Frozen leaf and face solve. No integration, namelist output clocks, snapshots or backups. Budget 2 GiB of temporary fixture maps. Available bytes %s.\n' "$available" > storage.txt
git -C "$repo" archive "$rev" -- patch/lagRamses/{qumond_composite.f90,amr_index.h} \
    amr/mpi_mod.f90 tests/{qumond_mpi_fixture,qumond_mpi_stub}.f90 \
    provenance/tools/{qumond_mpi,paired_composite}.py |tar xf -
old=$base/runs/qumond_cosmo_step_1747147
large=$base/runs/paired_wave_cooling_1762360_1
(cd "$old"
 grep -Eq 'VERIFIED|COMPLETE' COMPLETE
 sha256sum --status -c <<'SUM'
2be8525cc4c05a123bf5420e6151db4b619341f7549509cb93a98377cecafa66  qumond/composite_epoch_00002_leaf.tsv
5067b0f799e7a13ffe5c2f9ed403c40fffc2cfb5ef919c180913112c0a079f9a  qumond/composite_faces.tsv
SUM
)
(cd "$large";grep -Fxq RAR_COOLING_PAIR_VERIFIED COMPLETE;sha256sum --status -c full/artifacts.sha256)
mkdir native
cp "$large/full/audit.json" native/
grep -A2 'RAR_QUMOND_PUBLICATION_V1' "$large/full/run/run.log"|tail -3 > native/publication.txt
test "$(wc -w < native/publication.txt)" = 11
cp "$old/qumond/composite_epoch_00002_leaf.tsv" native/leaf.tsv
cp "$old/qumond/composite_faces.tsv" native/faces.tsv
ln -s "$large/full/run/entropy.bin" native/entropy.bin
sha256sum "$old/results.sha256" "$large/full/artifacts.sha256" > parents.sha256
sha256sum revision.txt job.sbatch storage.txt parents.sha256 amr/* patch/lagRamses/* tests/* provenance/tools/* native/* > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONPATH PYTHONOPTIMIZE
command -v mpiifx
mpiifx --version > compiler.txt
mkdir build
(cd build
 mpiifx -fpp -O2 -check bounds -traceback -I../patch/lagRamses \
   ../amr/mpi_mod.f90 ../tests/qumond_mpi_stub.f90 ../patch/lagRamses/qumond_composite.f90 \
   ../tests/qumond_mpi_fixture.f90 -o freeze
 mkdir serial
 cd serial
 ifx -fpp -DWITHOUTMPI -O2 -I../../patch/lagRamses -c ../../tests/qumond_mpi_stub.f90 ../../patch/lagRamses/qumond_composite.f90)
srun --ntasks=1 --mpi=pmi2 --cpu-bind=cores /home/kjhan/miniconda3/bin/python -Bs provenance/tools/qumond_mpi.py solve-prepare |tee geometry.txt
for fixture in gas64;do
    for n in 1 4;do
        srun --ntasks="$n" --mpi=pmi2 --cpu-bind=cores build/freeze "$fixture" > "$fixture.$n.log"
    done
done
srun --ntasks=1 --mpi=pmi2 --cpu-bind=cores /home/kjhan/miniconda3/bin/python -Bs provenance/tools/qumond_mpi.py solve-compare |tee report.txt
sha256sum --status -c inputs.sha256 parents.sha256
sha256sum build/freeze inputs.sha256 geometry.txt report.txt comparison.csv *.metrics *.log > artifacts.sha256
echo QUMOND_PARTITION_64_SOLVED > COMPLETE
