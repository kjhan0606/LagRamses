#!/bin/bash
#SBATCH --job-name=rar-g451-qbh-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_qbh_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_qbh_build_%j.err
# Replace the inventory object only, keeping both the reader and the dynamics fixed.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_qbh_build.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
old=$base/builds/g451_live_reader_q_1898189
parent=20592d9291c9dfa141cb983e72ee48cebcf1f022b183883904d6b1a57e996f93
original=$base/builds/peak_morton_1793072
cmp "$old/source/patch/lagRamses/restore_hdf5.f90" <(git -C "$repo" show "$rev:patch/lagRamses/restore_hdf5.f90")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 2147483648
out=$base/builds/g451_qbh_reader_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Diagnostic build only. 2 GiB allowance. No evolution or dumps.' >policy.txt
echo "$parent  $old/artifacts.sha256" >parents.sha256
sha256sum --strict --status -c parents.sha256
(cd "$old";test -s COMPLETE;test ! -e FAILED
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 unchanged.sha256 binary.sha256 parents.sha256)
mkdir -p source/bin source/patch/{cuRamses,lagRamses}
cp "$old/source/bin/"*.{o,mod} source/bin/
src=source/patch/lagRamses
cp "$old/$src/"{amr_index.h,rar_popiii*.inc} "$src/"
cat "$old/unchanged.sha256" "$old/binary.sha256" |grep -Ev 'source/bin/(diag_eint.o|ramses_final3d)$' >unchanged.sha256
sha256sum --strict --status -c unchanged.sha256
cp "$old/$src/restore_hdf5.f90" "$src/"
git -C "$repo" show "$rev:patch/cuRamses/diag_eint.f90" >source/patch/cuRamses/diag_eint.f90
echo "6b897e0d5750e95c297679b11413de00dc92a67387875d2c94199b03e2483aa3  $original/source/patch/cuRamses/diag_eint.f90" >>parents.sha256
sha256sum --strict --status -c parents.sha256
grep '^mpiifx .* -c ../patch/cuRamses/diag_eint.f90 -o diag_eint.o$' "$original/make.log" >compile.txt
cmp compile.txt <(sed 's@lagRamses/restore_hdf5.f90 -o restore_hdf5.o@cuRamses/diag_eint.f90 -o diag_eint.o@' "$old/compile.txt")
grep -Fq -- '-DRAR_POPIII_Q_MPI' compile.txt
cp "$old/link.txt" link.txt
test "$(wc -l <compile.txt)" = 1
test "$(wc -l <link.txt)" = 1
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
mpiifx --version >compiler.txt
cmp compiler.txt "$old/compiler.txt"
sha256sum "$src"/* compile.txt link.txt compiler.txt unchanged.sha256 >inputs.sha256
read -ra link <link.txt
read -ra compile <compile.txt
(cd source/bin
 "${compile[@]}"
 "${link[@]}") >build.log 2>&1
sha256sum --strict --status -c inputs.sha256 unchanged.sha256 parents.sha256
grep -aq RAR_QUMOND_SINK_REPARTITION_V1 source/bin/ramses_final3d
grep -aq RAR_MERGED_QUMOND_SEED_V1 source/bin/ramses_final3d
sha256sum source/bin/{diag_eint.o,ramses_final3d} >binary.sha256
sha256sum job.sbatch revision.txt parents.sha256 policy.txt inputs.sha256 compile.txt unchanged.sha256 binary.sha256 >artifacts.sha256
echo G451_QBH_DIAG_BUILT >COMPLETE
