#!/bin/bash
#SBATCH --job-name=rar-g451-qfield-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_qfield_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_qfield_build_%j.err
# Reuse the G451 QUMOND objects and sample both gradients at the first solve.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_qfield_build.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
old=$base/builds/peak_morton_1793072
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 2147483648
out=$base/builds/g451_qfield_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Diagnostic build only. 2 GiB allowance. No evolution or dumps.' >policy.txt
echo "c17cac5ea29321c51799d132f23348ae055f09437dea171d479e34670dba9d8d  $old/artifacts.sha256" >parents.sha256
reader=$base/builds/g451_qdirect_reader_1897171
echo "e6f09d99c805e903500d65cdf4cadf00401321b6b7e5531704f45fd254e19f8d  $reader/artifacts.sha256" >>parents.sha256
sha256sum --strict --status -c parents.sha256
(cd "$reader";grep -Fxq G451_QDIRECT_BUILT COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 unchanged.sha256 binary.sha256)
(cd "$old";sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
cmp "$old/source/bin/ramses_final3d" "$base/runs/g451_step621_q_1804835/ramses_final3d"
grep -Fxq '057190887c8c7136747de8c7921b309fee187268' "$old/revision.txt"
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$old/source/patch/lagRamses/amr_step.jaehyun.f90"
mkdir -p source/bin source/patch/{cuRamses,lagRamses}
cp "$reader/source/bin/"*.{o,mod} source/bin/
src=source/patch/lagRamses
cp "$old/$src/amr_index.h" "$src/"
cat "$reader"/{unchanged.sha256,binary.sha256} |grep -Ev 'source/bin/(qumond_composite_runtime[.](o|mod)|ramses_final3d)$' >unchanged.sha256
sha256sum --strict --status -c unchanged.sha256
obj=qumond_composite_runtime
git -C "$repo" show "057190887c8c7136747de8c7921b309fee187268:patch/lagRamses/$obj.f90" >original.f90
cmp "$old/$src/$obj.f90" original.f90
show g451_qfield.f90 >g451_qfield.f90
sed -e "/^    if(ierr\\/=0)call fail('force reconstruction')$/a\\    if(published_epoch<0)call g451_qfield(mesh,density,pn,gradient,a0,external,residual,balance)" \
    -e '/^contains$/r g451_qfield.f90' original.f90 >"$src/$obj.f90"
test "$(grep -c 'call g451_qfield(' "$src/$obj.f90")" = 1
sed -e '/^  subroutine g451_qfield(/,/^  end subroutine g451_qfield$/d' -e '/call g451_qfield(/d' "$src/$obj.f90" |cmp - original.f90
grep "^mpiifx .* -c ../patch/lagRamses/$obj.f90 -o $obj.o$" "$old/make.log" >compile.txt
cp "$reader/link.txt" link.txt
test "$(wc -l <compile.txt)" = 1
test "$(wc -l <link.txt)" = 1
sha256sum "$src"/* compile.txt link.txt unchanged.sha256 original.f90 g451_qfield.f90 >inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
mpiifx --version >compiler.txt
cmp compiler.txt "$old/compiler.txt"
read -ra link <link.txt
(cd source/bin
 while read -ra compile;do "${compile[@]}";done <../../compile.txt
 "${link[@]}") >build.log 2>&1
grep -aq qfield_cells source/bin/ramses_final3d
sha256sum --strict --status -c inputs.sha256 unchanged.sha256 parents.sha256
grep -aq RAR_QUMOND_REPARTITION_V1 source/bin/ramses_final3d
sha256sum source/bin/{qumond_composite_runtime.o,ramses_final3d} >binary.sha256
sha256sum job.sbatch revision.txt parents.sha256 policy.txt inputs.sha256 compile.txt compiler.txt unchanged.sha256 binary.sha256 >artifacts.sha256
echo G451_QFIELD_BUILT >COMPLETE
