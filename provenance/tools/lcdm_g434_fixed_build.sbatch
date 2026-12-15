#!/bin/bash
#SBATCH --job-name=rar-g434-fixed-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_fixed_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_fixed_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
reader=cf884fa669782cf38b48424d0c011dd8ea7315df
delta=provenance/tools/g434_fixed_map.patch
file=patch/lagRamses/flag_utils.kjhan.f90
runner=provenance/tools/lcdm_g434_fixed_build.sbatch
revision=${1:?Pass the full build script revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:$runner")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 4294967296
root=$base/builds/g434_fixed_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf 'build only, no simulations or dumps, free_bytes=%s\n' "$free" > output_policy.txt
printf 'reader=%s\nrunner=%s\n' "$reader" "$revision" > revisions.txt
cp "$0" job.sbatch
git -C "$repo" show "$revision:provenance/tools/lcdm_g434_build_parity.py" > build_parity.py
git clone --quiet --shared --no-checkout "$repo" source
git -C source checkout --quiet --detach "$reader"
git -C source show "$revision:$delta" > fixed_map.patch
git -C source apply --check ../fixed_map.patch
git -C source apply ../fixed_map.patch
test "$(git -C source diff --name-only)" = "$file"
git -C source diff -- "$file" > applied.patch
sha256sum fixed_map.patch | cut -d ' ' -f1 > fixed_map.patch.sha256
sha256sum source/patch/lagRamses/init_flow_fine.f90 | cut -d ' ' -f1 > init_flow_fine.sha256

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
module list > modules.txt 2>&1
mpiifx --version > compiler.txt
export OMP_NUM_THREADS=1
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
helpers='dust_pah_atomization.o dust_pah_hydrogen.o dust_pah_live_model.o dust_pah_radiation.o dust_stochastic.o snrt_dust_contract.o snrt_dust_ir.o snrt_moving_scatter.o'
args=(NVECTOR=32 HDF5=1 USE_FFTW=1 USE_CUDA=0 SNRT=0 "SNRT_MODOBJ=$helpers")
printf '%s\n' "${args[@]}" > build_options.txt
make -n -C source/bin -j1 "${args[@]}" > planned.log 2>&1
python3 -B build_parity.py . planned.log > planned_parity.json
make -C source/bin -j1 "${args[@]}" > make.log 2>&1
grep -F -- "-c ../$file" make.log | grep -F -- '-DNVAR=18' | grep -F -- '-DNPRE=8' > flag_command.txt
grep -Fq -- '-c ../patch/lagRamses/init_flow_fine.f90' make.log
# Verify the compiled tree still has exactly the approved tracked change.
git -C source diff HEAD -- | cmp - applied.patch
python3 -B build_parity.py . > build_parity.json
cmp planned_parity.json build_parity.json
cp source/bin/ramses_final3d .
test -x ramses_final3d
for marker in RAR_IC_DENSITY_DETAIL RAR_AMR_MAP; do
    grep -aFq "$marker" ramses_final3d
done
ldd ramses_final3d > libraries.txt
if grep -Fq 'not found' libraries.txt; then exit 1; fi
sha256sum ramses_final3d build_parity.py build_parity.json planned.log planned_parity.json revisions.txt job.sbatch output_policy.txt applied.patch fixed_map.patch fixed_map.patch.sha256 \
    init_flow_fine.sha256 compiler.txt modules.txt build_options.txt make.log flag_command.txt \
    libraries.txt "source/$file" source/patch/lagRamses/init_flow_fine.f90 > PAYLOAD.sha256
sha256sum -c --status PAYLOAD.sha256
echo G434_FIXED_BUILD_COMPLETE > COMPLETE
