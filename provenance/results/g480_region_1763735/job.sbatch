#!/bin/bash
#SBATCH --job-name=rar-g480-region-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_region_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_region_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
old=$base/builds/g434_birth_1752438
src=56bc54a36985661b729756277967e01d8d52e9b9
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_region_build.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 4294967296
out=$base/builds/g480_region_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
echo "$src" > solver.txt
cp "$0" job.sbatch
(cd "$old"; echo 'bdb6f88afdd358878d67e090cb5e09571005614d61f7427c29f453d1f0615885  PAYLOAD.sha256' | sha256sum -c --status
sha256sum -c --status PAYLOAD.sha256 physics_sources.sha256)
sha256sum "$old"/{PAYLOAD.sha256,physics_sources.sha256,build_options.txt} > parents.sha256
mkdir source
git -C "$repo" archive "$src" amr bin hydro io mhd pario patch pm poisson rhd rt turb utils/scripts provenance/tools/rar_popiii{,_embed}.py | tar -xC source
cp "$old/source/patch/lagRamses/rar_popiii_data.inc" source/patch/lagRamses/
sha256sum -c --status "$old/physics_sources.sha256"
unit=source/patch/cuRamses/godunov_fine.kjhan.f90
git -C "$repo" show "$rev:provenance/tools/g480_pfix.inc" > receipt.inc
test "$(grep -c "^111 format('  +Entering set_uold" "$unit")" -eq 1
sed -i "/^111 format('  +Entering set_uold/i\  call rar_pressure_receipt(ilevel,dx)" "$unit"
printf '\n' >> "$unit"
cat receipt.inc >> "$unit"
diag=source/patch/cuRamses/diag_eint.f90
cp "$diag" diag_original.f90
git -C "$repo" show "$rev:provenance/tools/g480_region.inc" > region.inc
test "$(grep -c '^  call diag_rar_inventory_core(label,0)' "$diag")" -eq 1
sed -i "/^  call diag_rar_inventory_core(label,0)/a\\  if(trim(label)=='after_cooling')call rar_region_state()" "$diag"
printf '\n' >> "$diag"
cat region.inc >> "$diag"
sha256sum "$unit" receipt.inc "$diag" region.inc > diagnostic.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$old/compiler.txt"
cp "$old/build_options.txt" .
mapfile -t args < build_options.txt
make -C source/bin -j1 "${args[@]}" GITBRANCH=HEAD GITHASH="$src-region" GITREPO="$(git -C "$repo" remote get-url origin)" > make.log 2>&1
grep -F -- '-c ../patch/cuRamses/godunov_fine.kjhan.f90 -o godunov_fine.kjhan.o' make.log > command.txt
grep -F -- '-c ../patch/cuRamses/godunov_fine.kjhan.f90 -o godunov_fine.kjhan.o' "$old/make.log" | cmp - command.txt
line='-c ../patch/cuRamses/diag_eint.f90 -o diag_eint.o'
grep -F -- "$line" make.log > region_command.txt
grep -F -- "$line" "$old/make.log" | cmp - region_command.txt
cp source/bin/ramses_final3d .
for marker in RAR_REGION_V1 RAR_PRESSURE_V1 RAR_BIRTH_MASK RAR_FRW_CLOCK RAR_GLOBAL_INVENTORY_V1 RAR_POPIII_V1; do
    grep -aFq "$marker" ramses_final3d
done
ldd ramses_final3d > libraries.txt
if grep -q 'not found' libraries.txt; then exit 1; fi
sha256sum -c --status diagnostic.sha256 parents.sha256
test "$(grep -Fc "  $diag" "$old/physics_sources.sha256")" -eq 1
sed "s|  $diag$|  diag_original.f90|" "$old/physics_sources.sha256" > unmodified.sha256
sha256sum -c --status unmodified.sha256
git -C "$repo" show "$src:patch/cuRamses/diag_eint.f90" | cmp - diag_original.f90
{ sed "/^  call diag_rar_inventory_core(label,0)/a\\  if(trim(label)=='after_cooling')call rar_region_state()" diag_original.f90
  printf '\n'
  cat region.inc
} | cmp - "$diag"
sha256sum ramses_final3d > binary.sha256
sha256sum revision.txt solver.txt job.sbatch parents.sha256 build_options.txt compiler.txt unmodified.sha256 diagnostic.sha256 command.txt region_command.txt binary.sha256 > artifacts.sha256
echo G480_REGION_BUILT > COMPLETE
