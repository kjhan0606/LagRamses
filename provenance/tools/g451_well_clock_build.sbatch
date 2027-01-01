#!/bin/bash
#SBATCH --job-name=rar-g451-well-build
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_well_clock_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_well_clock_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_well_clock_build.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 2147483648
old=$base/builds/g451_force_clock_1900059
out=$base/builds/g451_well_clock_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Private diagnostic build, 2 GiB allowance. No evolution, dumps or backups.' >policy.txt
echo "382724e5cb60d378efcabbf21cb6296c9141d8aeef0b5030b1a95e35213ce9cd  $old/artifacts.sha256" >parents.sha256
sha256sum --strict --status -c parents.sha256
(cd "$old"; grep -Fxq G451_FORCE_CLOCK_BUILT COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 binary.sha256 unchanged.sha256)
src=source/patch/lagRamses
mkdir -p "$src" source/bin
cp "$old/source/bin/"*.{o,mod} source/bin/
cp "$old"/{compile.txt,link.txt,unchanged.sha256,original.f90} .
sha256sum --strict --status -c unchanged.sha256
cp "$old/$src"/{amr_index.h,bimond_rational.f90} "$src/"
cmp original.f90 <(git -C "$repo" show 057190887c8c7136747de8c7921b309fee187268:patch/lagRamses/amr_step.jaehyun.f90)
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' original.f90
show g451_well_clock.f90 >g451_well_clock.f90
file=$src/amr_step.jaehyun.f90
# rho_fine reuses phi for the refinement map. Sample before that write.
sed -e '/^     if(.not.qh_evolve)call rho_fine(ilevel,icount)$/i\     call g451_well_clock(ilevel,1)' \
    -e '/^        call synchro_hydro_fine(ilevel,+0.5\*dtnew(ilevel))$/a\        call g451_well_clock(ilevel,2)' original.f90 >"$file"
test "$(grep -Fxc '     call g451_well_clock(ilevel,1)' "$file")" = 1
test "$(grep -Fxc '        call g451_well_clock(ilevel,2)' "$file")" = 1
cmp original.f90 <(grep -v 'call g451_well_clock(' "$file")
echo >>"$file"; cat g451_well_clock.f90 >>"$file"
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
mpiifx --version >compiler.txt
cmp compiler.txt "$old/compiler.txt"
sha256sum "$src"/* original.f90 g451_well_clock.f90 compile.txt link.txt compiler.txt unchanged.sha256 >inputs.sha256
read -ra link <link.txt
read -ra compile <compile.txt
(cd source/bin; "${compile[@]}"; "${link[@]}") >build.log 2>&1
sha256sum --strict --status -c parents.sha256 inputs.sha256 unchanged.sha256
grep -aqF 'well_grid.txt' source/bin/ramses_final3d
sha256sum source/bin/amr_step.jaehyun.o source/bin/ramses_final3d >binary.sha256
sha256sum job.sbatch revision.txt policy.txt compile.txt inputs.sha256 unchanged.sha256 parents.sha256 binary.sha256 >artifacts.sha256
echo G451_WELL_CLOCK_BUILT >COMPLETE
