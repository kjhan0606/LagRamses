#!/bin/bash
#SBATCH --job-name=rar-g434-jeans-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_jeans_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_jeans_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
source_revision=9caad93707e30ecb12ce3e29449a0a46832f3b20
runner=provenance/tools/lcdm_g434_jeans_build.sbatch
revision=${1:?Pass the full runner revision}
variants=(legacy proper)
patches=(ledger proper)
if [[ $# == 2 && $2 == --thermal ]]; then
    variants=(proper thermal)
    patches+=(thermal)
else
    test "$#" = 1
fi
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:$runner")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 8589934592
root=$base/builds/g434_jeans_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'if [[ ! -f "$root/COMPLETE" ]]; then touch "$root/FAILED"; fi' EXIT
cd "$root"
printf 'build only, no simulations or dumps, free_bytes=%s\n' "$free" > output_policy.txt
printf 'source=%s\nrunner=%s\n' "$source_revision" "$revision" > revisions.txt
cp "$0" job.sbatch
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
module list > modules.txt 2>&1
mpiifx --version > compiler.txt
export OMP_NUM_THREADS=1
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
# Link the dependency-only helpers used by the non-RT cooling path.
helpers='dust_pah_atomization.o dust_pah_hydrogen.o dust_pah_live_model.o dust_pah_radiation.o dust_stochastic.o snrt_dust_contract.o snrt_dust_ir.o snrt_moving_scatter.o'
args=(NVECTOR=32 HDF5=1 USE_FFTW=1 USE_CUDA=0 SNRT=0 PHASE0_STELLAR_ENRICHMENT=1 "SNRT_MODOBJ=$helpers")
printf '%s\n' "${args[@]}" > build_options.txt
file=patch/cuRamses/cooling_fine.kjhan.f90
git -C "$repo" show "$source_revision:$file" > original.f90
for name in "${patches[@]}"; do
    git -C "$repo" show "$revision:provenance/tools/g434_jeans_$name.patch" > "$name.patch"
done
for tool in lcdm_g434_build_parity lcdm_g434_jeans_pair; do
    git -C "$repo" show "$revision:provenance/tools/$tool.py" > "$tool.py"
done
sha256sum original.f90 *.patch *.py job.sbatch output_policy.txt revisions.txt compiler.txt modules.txt build_options.txt > inputs.sha256
for name in "${variants[@]}"; do
    mkdir "$name"
    cd "$root/$name"
    git clone --quiet --shared --no-checkout "$repo" source
    git -C source checkout --quiet --detach "$source_revision"
    test "$(git -C source rev-parse HEAD)" = "$source_revision"
    test -z "$(git -C source status --porcelain)"
    test ! -e source/bin/ramses_final3d
    git -C source apply "$root/ledger.patch"
    if [[ $name != legacy ]]; then git -C source apply "$root/proper.patch"; fi
    if [[ $name == thermal ]]; then git -C source apply "$root/thermal.patch"; fi
    test "$(git -C source diff HEAD --name-only)" = "$file"
    git -C source diff HEAD -- > applied.patch
    make -n -C source/bin -j1 "${args[@]}" > planned.log 2>&1
    cd "$root"
done
python3 -B lcdm_g434_jeans_pair.py planned.log > planned.json
for name in "${variants[@]}"; do
    cd "$root/$name"
    make -C source/bin -j1 "${args[@]}" > make.log 2>&1
    files=(lagRamses/{amr_parameters.jaehyun,read_hydro_params,init_flow_fine,init_part,amr_step.jaehyun,star_formation.kjhan,sink_particle.kjhan,stellar_ramses_runtime,feedback.kjhan3,agn_feedback_deposition} cuRamses/{diag_eint,cooling_fine.kjhan})
    for unit in "${files[@]}"; do
        command_line=$(grep -F -- "-c ../patch/$unit.f90 -o ${unit##*/}.o" make.log)
        [[ "$command_line" != *$'\n'* ]]
        for flag in -DNDIM=3 -DNVAR=18 -DNENER=0 -DNPRE=8 -DHDF5 -DUSE_FFTW -DPHASE0_STELLAR_ENRICHMENT; do
            [[ " $command_line " == *" $flag "* ]]
        done
        if grep -Eq -- ' -D(SNRT|DUST_LIVE|USE_CUDA)(=| )' <<< "$command_line"; then exit 1; fi
        printf '%s\n' "$command_line" >> physics_commands.txt
        sha256sum "source/patch/$unit.f90" >> physics_sources.sha256
    done
    cp source/bin/ramses_final3d .
    test -x ramses_final3d
    for marker in RAR_JEANS_V1 RAR_BIRTH_MASK RAR_COOLING_FRW_INTEGRAL RAR_FRW_CLOCK RAR_GLOBAL_INVENTORY_V1 PHASE0_YIELD_TABLE; do
        grep -aFq "$marker" ramses_final3d
    done
    nm --defined-only ramses_final3d > symbols.txt
    for symbol in enforce_eeos_after_sink_ init_eeos_poly_coeff_ sub2_star_formation_ kjhan_make_sink_ agn_select_scalar_fields_ thermal_feedback_ \
        amr_parameters_mp_rar_birth_allowed_ amr_parameters_mp_rar_seed_densities_; do
        grep -Eq "[[:space:]]${symbol}$" symbols.txt
    done
    ldd ramses_final3d > libraries.txt
    if grep -Fq 'not found' libraries.txt; then exit 1; fi
    sha256sum -c --status physics_sources.sha256
    git -C source diff HEAD -- | cmp - applied.patch
    sha256sum ramses_final3d applied.patch planned.log make.log physics_commands.txt physics_sources.sha256 \
        symbols.txt libraries.txt "source/$file" source/bin/cooling_fine.kjhan.o > PAYLOAD.sha256
    sha256sum -c --status PAYLOAD.sha256
    cd "$root"
done
python3 -B lcdm_g434_jeans_pair.py make.log > compiled.json
cmp planned.json compiled.json
for part in ramses_final3d source/bin/cooling_fine.kjhan.o; do
    if cmp -s "${variants[0]}/$part" "${variants[1]}/$part"; then exit 1; fi
done
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 planned.json compiled.json "${variants[@]/%//PAYLOAD.sha256}" > comparison.sha256
sha256sum -c --status comparison.sha256
echo G434_JEANS_PAIR_BUILT > COMPLETE
