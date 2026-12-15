#!/bin/bash
#SBATCH --job-name=rar-g434-birth-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_birth_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_birth_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
source_revision=9caad93707e30ecb12ce3e29449a0a46832f3b20
runner=provenance/tools/lcdm_g434_birth_build.sbatch
revision=${1:?Pass the full runner revision}
phase=0
cic=0
tree=0
popiii=0
adaptive=0
trace12=0
stencil12=0
if [[ $# == 2 && $2 == --adaptive ]]; then adaptive=1; source_revision=$revision
elif [[ $# == 2 && ( $2 == --trace12 || $2 == --stencil12 ) ]]; then
    if [[ $2 == --stencil12 ]]; then stencil12=1; fi
    trace12=1; adaptive=1; popiii=1
    source_revision=56bc54a36985661b729756277967e01d8d52e9b9
elif [[ $# == 2 && $2 == --popiii ]]; then adaptive=1; popiii=1; source_revision=$revision
elif [[ $# == 2 && $2 == --tree ]]; then phase=1; cic=1; tree=1
elif [[ $# == 2 && $2 == --cic ]]; then phase=1; cic=1
elif [[ $# == 2 && $2 == --phase ]]; then phase=1
else test "$#" = 1; fi
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:$runner")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 4294967296
root=$base/builds/g434_birth_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'if [[ ! -f "$root/COMPLETE" ]]; then touch "$root/FAILED"; fi' EXIT
cd "$root"
printf 'build only, no simulations or dumps, free_bytes=%s\n' "$free" > output_policy.txt
printf 'source=%s\nrunner=%s\n' "$source_revision" "$revision" > revisions.txt
cp "$0" job.sbatch
if ((adaptive)); then echo adaptive=1 >> revisions.txt; fi
git clone --quiet --shared --no-checkout "$repo" source
git -C source checkout --quiet --detach "$source_revision"
test "$(git -C source rev-parse HEAD)" = "$source_revision"
test -z "$(git -C source status --porcelain)"
test ! -e source/bin/ramses_final3d
if ((trace12)); then
    for name in g434_trace12.py g434_trace12.inc; do
        git -C "$repo" show "$revision:provenance/tools/$name" > "$name"
    done
    python3 -IB g434_trace12.py
    if ((stencil12)); then
        git -C "$repo" show "$revision:provenance/tools/g434_stencil12.py" > g434_stencil12.py
        git -C "$repo" show "$revision:provenance/results/g434_trace_audit_1759093/cells.csv" > cells.csv
        python3 -IB g434_stencil12.py
        sha256sum g434_stencil12.py cells.csv >> physics_sources.sha256
        echo stencil12=1 >> revisions.txt
    fi
    git -C source diff > trace12.patch
    sha256sum g434_trace12.py g434_trace12.inc trace12.patch >> physics_sources.sha256
    echo trace12=1 >> revisions.txt
fi
if ((phase)); then
    git -C "$repo" show "$revision:provenance/tools/g434_phase.patch" > phase.patch
    git -C source apply ../phase.patch
    test "$(git -C source diff --name-only)" = patch/lagRamses/init_part.f90
    echo phase=1 >> revisions.txt
fi
if ((cic)); then
    for name in lcdm_g434_cic_patch.py g434_cic_trace.inc; do
        git -C "$repo" show "$revision:provenance/tools/$name" > "$name"
    done
    python3 -IB lcdm_g434_cic_patch.py source
    if ((tree)); then
        for f in g434_tree.inc lcdm_g434_tree_patch.py; do
            git -C "$repo" show "$revision:provenance/tools/$f" > "$f"
        done
        python3 -IB lcdm_g434_tree_patch.py source
        echo tree=1 >> revisions.txt
    fi
    git -C source diff HEAD > diagnostic.patch
    echo cic=1 >> revisions.txt
fi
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
if ((popiii)); then
    echo popiii=1 >> revisions.txt
    src=/gpfs/kjhan/LRD_JWST/external/g2_candidates/heger_woosley2010_popiii/table8.dat.gz
    OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -EB source/provenance/tools/rar_popiii_embed.py "$src" source/patch/lagRamses/rar_popiii_data.inc
    sha256sum source/patch/lagRamses/rar_popiii{,_data}.inc source/provenance/tools/rar_popiii{,_embed}.py >> physics_sources.sha256
    args+=(RAR_POPIII=1)
    echo RAR_POPIII=1 >> build_options.txt
fi
make -C source/bin -j1 "${args[@]}" > make.log 2>&1
files=(lagRamses/{amr_parameters.jaehyun,read_hydro_params,init_flow_fine,init_part,amr_step.jaehyun,star_formation.kjhan,sink_particle.kjhan,stellar_ramses_runtime,feedback.kjhan3,agn_feedback_deposition} cuRamses/{diag_eint,cooling_fine.kjhan})
if ((cic)); then files+=(cuRamses/{move,synchro}_fine.kjhan); fi
if ((trace12)); then files+=(cuRamses/{godunov_fine,synchro_hydro_fine}.kjhan); fi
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
if ((trace12)); then grep -aFq RAR_TRACE12_V1 ramses_final3d; fi
if ((stencil12)); then
    for name in entry stencil faces;do grep -aFq "RAR_SITE12_$name" ramses_final3d; done
fi
if ((popiii)); then
    grep -aFq RAR_POPIII_V1 ramses_final3d
fi
if ((phase)); then
    grep -aFq RAR_G434_PHASE_V1 ramses_final3d
    sha256sum phase.patch >> physics_sources.sha256
fi
if ((cic)); then
    grep -aFq RAR_TRACE_CIC_V1 ramses_final3d
    grep -aFq RAR_TRACE_IDS_V1 ramses_final3d
    sha256sum diagnostic.patch lcdm_g434_cic_patch.py g434_cic_trace.inc >> physics_sources.sha256
fi
if ((tree)); then
    grep -aFq RAR_G434_TREE_V1 ramses_final3d
    sha256sum g434_tree.inc lcdm_g434_tree_patch.py >> physics_sources.sha256
fi
for marker in RAR_BIRTH_MASK RAR_COOLING_FRW_INTEGRAL RAR_FRW_CLOCK RAR_GLOBAL_INVENTORY_V1 PHASE0_YIELD_TABLE; do
    grep -aFq "$marker" ramses_final3d
done
nm --defined-only ramses_final3d > symbols.txt
for symbol in sub2_star_formation_ kjhan_make_sink_ agn_select_scalar_fields_ thermal_feedback_ \
    amr_parameters_mp_rar_birth_allowed_ amr_parameters_mp_rar_seed_densities_; do
    grep -Eq "[[:space:]]${symbol}$" symbols.txt
done
if ((adaptive)); then
    grep -Eq '[[:space:]]amr_parameters_mp_rar_birth_map_valid_$' symbols.txt
    grep -aFq "invalid RAR birth map" ramses_final3d
fi
ldd ramses_final3d > libraries.txt
if grep -Fq 'not found' libraries.txt; then exit 1; fi
sha256sum -c --status physics_sources.sha256
sha256sum ramses_final3d revisions.txt job.sbatch output_policy.txt compiler.txt modules.txt \
    build_options.txt make.log physics_commands.txt physics_sources.sha256 symbols.txt libraries.txt > PAYLOAD.sha256
sha256sum -c --status PAYLOAD.sha256
echo G434_BIRTH_BUILD_COMPLETE > COMPLETE
