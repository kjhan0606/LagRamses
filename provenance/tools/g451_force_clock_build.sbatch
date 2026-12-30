#!/bin/bash
#SBATCH --job-name=rar-g451-clock-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_force_clock_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_force_clock_build_%j.err
# Instrument a private copy of the G451 step routine. No hydro or output.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
parent=057190887c8c7136747de8c7921b309fee187268
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_force_clock_build.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
old=$base/builds/g451_live_reader_l_1897471
initial=$base/builds/peak_morton_1791971
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 2147483648
out=$base/builds/g451_force_clock_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Only the step object changes. No evolution, dumps or backups. Allow 2 GiB for the build.' >policy.txt
cat >parents.sha256 <<EOF
96f60dc908550f0553208198c626593bcdf40530f198172392d57c1611f16219  $old/artifacts.sha256
914ab27ccebe4e7c7d01c8c438e8cc869c3ac32f934e3321f8ba248ebcb5ed6d  $initial/artifacts.sha256
EOF
sha256sum --strict --status -c parents.sha256
(cd "$old";grep -Fxq G451_LIVE_BUILT_l COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 binary.sha256 unchanged.sha256)
(cd "$initial";grep -Fxq "$parent" revision.txt
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 objects.sha256)
src=source/patch/lagRamses
mkdir -p "$src" source/bin
cp "$old/source/bin/"*.{o,mod} source/bin/
cat "$old"/{unchanged.sha256,binary.sha256}|grep -Ev 'source/bin/(amr_step.jaehyun.o|ramses_final3d)$' >unchanged.sha256
sha256sum --strict --status -c unchanged.sha256
for name in amr_index.h bimond_rational.f90 amr_step.jaehyun.f90;do
    git -C "$repo" show "$parent:patch/lagRamses/$name" >"$src/$name"
    cmp "$initial/$src/$name" "$src/$name"
done
mv "$src/amr_step.jaehyun.f90" original.f90
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' original.f90
show g451_force_clock.f90 >g451_force_clock.f90
file=$src/amr_step.jaehyun.f90
sed -e '/^        call synchro_hydro_fine(ilevel,-0.5\*dtnew(ilevel))$/i\        call g451_force_clock(ilevel,1)' \
    -e '/^        call synchro_hydro_fine(ilevel,+0.5\*dtnew(ilevel))$/a\        call g451_force_clock(ilevel,2)' original.f90 >"$file"
for phase in 1 2;do test "$(grep -Fxc "        call g451_force_clock(ilevel,$phase)" "$file")" = 1;done
cmp original.f90 <(grep -v 'call g451_force_clock(' "$file")
echo >>"$file";cat g451_force_clock.f90 >>"$file"
grep '^mpiifx .* -c ../patch/lagRamses/amr_step.jaehyun.f90 -o amr_step.jaehyun.o$' "$initial/make.log" >compile.txt
cp "$old/link.txt" link.txt
test "$(wc -l <compile.txt)" = 1
test "$(wc -l <link.txt)" = 1
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
mpiifx --version >compiler.txt
cmp compiler.txt "$old/compiler.txt"
sha256sum "$src"/* original.f90 g451_force_clock.f90 compile.txt link.txt compiler.txt unchanged.sha256 >inputs.sha256
read -ra link <link.txt
read -ra compile <compile.txt
(cd source/bin; "${compile[@]}"; "${link[@]}") >build.log 2>&1
sha256sum --strict --status -c parents.sha256 inputs.sha256 unchanged.sha256
grep -aq 'clock_cells.txt' source/bin/ramses_final3d
sha256sum source/bin/amr_step.jaehyun.o source/bin/ramses_final3d >binary.sha256
sha256sum job.sbatch revision.txt policy.txt compile.txt inputs.sha256 unchanged.sha256 parents.sha256 binary.sha256 >artifacts.sha256
echo G451_FORCE_CLOCK_BUILT >COMPLETE
