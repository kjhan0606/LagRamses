#!/bin/bash
#SBATCH --job-name=rar-g451-visit-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_visit_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_visit_build_%j.err
# Add one observation to a private copy of the compiled LCDM source.
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_visit_build.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
old=$base/builds/peak_morton_1791971
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 2147483648
out=$base/builds/g451_visit_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Diagnostic build only. 2 GiB allowance. No evolution or dumps.' >policy.txt
echo "914ab27ccebe4e7c7d01c8c438e8cc869c3ac32f934e3321f8ba248ebcb5ed6d  $old/artifacts.sha256" >parents.sha256
sha256sum --strict --status -c parents.sha256
(cd "$old";sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
cmp "$old/source/bin/ramses_final3d" "$base/runs/g451_scale_l_Z6yTUWH0/ramses_final3d"
grep -Fxq '057190887c8c7136747de8c7921b309fee187268' "$old/revision.txt"
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$old/source/patch/lagRamses/amr_step.jaehyun.f90"
mkdir -p source/bin source/patch/{cuRamses,lagRamses}
cp "$old/source/bin/"*.{o,mod} source/bin/
cp "$old/source/patch/lagRamses/amr_index.h" source/patch/lagRamses/
cp "$old/objects.sha256" .
sha256sum --strict --status -c objects.sha256
diag=source/patch/cuRamses/diag_eint.f90
cp "$old/$diag" original.f90
show g451_visit.f90 >g451_visit.f90
test "$(grep -Fxc '  call diag_rar_inventory_core(label,0)' original.f90)" = 1
sed '/^  call diag_rar_inventory_core(label,0)$/a\  call g451_visit_log(label)' original.f90 >"$diag"
echo >>"$diag";cat g451_visit.f90 >>"$diag"
grep '^mpiifx .* -c ../patch/cuRamses/diag_eint.f90 -o diag_eint.o$' "$old/make.log" >compile.txt
grep '^mpiifx .* -o ramses_final3d ' "$old/make.log" >link.txt
test "$(wc -l <compile.txt)" = 1
test "$(wc -l <link.txt)" = 1
sha256sum original.f90 "$diag" source/patch/lagRamses/amr_index.h g451_visit.f90 compile.txt link.txt objects.sha256 >inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
mpiifx --version >compiler.txt
cmp compiler.txt "$old/compiler.txt"
read -ra compile <compile.txt
read -ra link <link.txt
(cd source/bin; "${compile[@]}"; "${link[@]}") >build.log 2>&1
grep -v 'source/bin/diag_eint.o$' objects.sha256 >unchanged.sha256
sha256sum --strict --status -c inputs.sha256 unchanged.sha256 parents.sha256
grep -aq G451_VISIT_V1 source/bin/ramses_final3d
sha256sum source/bin/{diag_eint.o,ramses_final3d} >binary.sha256
sha256sum job.sbatch g451_visit.f90 revision.txt parents.sha256 policy.txt inputs.sha256 compile.txt link.txt compiler.txt unchanged.sha256 binary.sha256 >artifacts.sha256
echo G451_VISIT_BUILT >COMPLETE
