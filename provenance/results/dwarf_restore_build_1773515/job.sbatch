#!/bin/bash
#SBATCH --job-name=rar-dwarf-restore-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_restore_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_restore_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ref=$base/builds/1259620
rev=$1
old=fd43ea8eaa988e08ac51111c0665e44e9f918b6c
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_dwarf_restore_build.sbatch")
root=$base/builds/dwarf_restore_build_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$old" > base_revision.txt
src=patch/lagRamses/restore_hdf5.f90
git -C "$repo" archive "$old" amr bin hydro io mhd pario patch/lagRamses patch/cuRamses aton pm poisson rhd rt turb utils | tar xf -
git -C "$repo" diff 22a6671e94c46b6268d15dc2a157346859590a34^ 22a6671e94c46b6268d15dc2a157346859590a34 -- "$src" > extent.patch
grep -q 'full periodic Hilbert extent' extent.patch
patch --batch --fuzz=0 -p1 < extent.patch
obj=/home/kjhan/BackUP/rar/build/qumond_fix_cpu_20261103/bin
(cd "$obj"; sha256sum --strict --status -c "$ref/executable.sha256")
module purge
set +eu
source /opt/ohpc/pub/intel/oneapi-2025.03/setvars.sh > intel.log 2>&1
set -eu
command -v mpiifx | cmp - "$ref/compiler_path.txt"
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$ref/compiler.txt"
cmp <(git -C "$repo" show "$old:patch/lagRamses/amr_index.h") patch/lagRamses/amr_index.h
export OMP_NUM_THREADS=1
helpers=$(cat "$ref/additional_link_objects.txt")
cd bin
make clean > ../build.log 2>&1
make NVECTOR=32 HDF5=1 USE_FFTW=1 USE_CUDA=0 SNRT=0 SNRT_MODOBJ="$helpers" GITBRANCH=dwarf-restore GITHASH="$old+22a6671e" GITREPO=git@github.com:kjhan0606/LagRamses.git >> ../build.log 2>&1
cd ..
cp bin/ramses_final3d .
grep -aFq 'full periodic Hilbert extent' ramses_final3d
grep -Fq ' -o restore_hdf5.o' build.log
sha256sum revision.txt base_revision.txt job.sbatch compiler.txt build.log extent.patch patch/lagRamses/{restore_hdf5.f90,amr_index.h} bin/restore_hdf5.o ramses_final3d > artifacts.sha256
echo DWARF_RESTORE_BUILD_VERIFIED > COMPLETE
