#!/bin/bash
#SBATCH --job-name=rar-g451-live-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_live_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_live_build_%j.err
# Rebuild the reader against the tested G451 native restart build.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_live_build.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
model=$2
case "$model" in
 l) old=$base/builds/g451_direct_reader_1897105
    parent=976381463519144b784216b09a4322bd950d5061ab2a56cb18367f1070538dae ;;
 q) old=$base/builds/g451_qdirect_reader_1897171
    parent=e6f09d99c805e903500d65cdf4cadf00401321b6b7e5531704f45fd254e19f8d ;;
 *) exit 2 ;;
esac
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 2147483648
out=$base/builds/g451_live_reader_${model}_$SLURM_JOB_ID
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
cat "$old/unchanged.sha256" "$old/binary.sha256" |grep -Ev 'source/bin/(restore_hdf5.o|ramses_final3d)$' >unchanged.sha256
sha256sum --strict --status -c unchanged.sha256
git -C "$repo" show "$rev:patch/lagRamses/restore_hdf5.f90" >"$src/restore_hdf5.f90"
grep '^mpiifx .* -c ../patch/lagRamses/restore_hdf5.f90 -o restore_hdf5.o$' "$old/compile.txt" >compile.txt
grep -Fq -- "-DRAR_POPIII_${model^^}_MPI" compile.txt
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
grep -aq RAR_LIVE_REPARTITION_V1 source/bin/ramses_final3d
sha256sum source/bin/{restore_hdf5.o,ramses_final3d} >binary.sha256
sha256sum job.sbatch revision.txt parents.sha256 policy.txt inputs.sha256 compile.txt unchanged.sha256 binary.sha256 >artifacts.sha256
echo "G451_LIVE_BUILT_$model" >COMPLETE
