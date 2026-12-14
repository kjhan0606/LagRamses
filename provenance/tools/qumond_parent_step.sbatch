#!/bin/bash
#SBATCH --job-name=rar-parent-step
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_parent_step_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_parent_step_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/qumond_cosmo_step_1747147
root=$base/runs/qumond_parent_step_${SLURM_JOB_ID:?}
revision=${1:?full source commit}
[[ $# == 1 || ( $# == 2 && $2 == --velocity ) ]]
mode=${2:-reuse}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_parent_step.sbatch")
grep -Fxq COSMO_STEP_VERIFIED "$parent/COMPLETE"
test ! -e "$parent/FAILED"
ic=$base/initial_conditions/qumond_lcdm_grafic_z49_n256_1260246
grep -Fxq GRAFIC_N256_CONDITIONAL_PAIR_COMPLETE "$ic/COMPLETE"
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
git -C "$repo" archive "$revision" tests/check_grafic_zoom_reader.py tests/check_qumond_cosmo_step.py \
    tests/check_qumond_parent_step.py tests/qumond_parent_force.py tests/qumond_cosmo_step.nml.in provenance/results/qumond_parent_spectra_1749701/{archive.sha256,normalization.json} \
    provenance/results/qumond_cosmo_paired_1747147/executable.sha256 | tar xf -
extra_inputs=()
extra_outputs=()
verify=--verify
if [[ $mode == --velocity ]]; then
    verify=--verify-velocity
    solver=1c16c4d163b3035598ddd4fbbd2a9316728fde04
    git clone --quiet --shared --no-checkout "$repo" source
    git -C source checkout --quiet --detach "$solver"
    git -C "$repo" show "$revision:provenance/tools/qumond_initial_gas.patch" > initial.patch
    git -C "$repo" show "$revision:provenance/tools/rar_uniform_cpu_build.sh" > build.sh
    git -C source apply "$root/initial.patch"
    echo "$solver" > solver_revision.txt
    extra_inputs=(initial.patch build.sh solver_revision.txt source/patch/lagRamses/qumond_composite_runtime.f90)
else
    sha256sum -c --status provenance/results/qumond_cosmo_paired_1747147/executable.sha256
    cp "$parent/source/bin/ramses_final3d" .
    echo '9f527285ea41b01111103e43a0fe6db46128dd54c2d74c10aa584d5eb5306dce  ramses_final3d' | sha256sum -c --status
fi
cp "$0" job.sbatch
echo "$revision" > revision.txt
cp provenance/results/qumond_parent_spectra_1749701/normalization.json .
grep '/ics_qumond/level_008/ic_' provenance/results/qumond_parent_spectra_1749701/archive.sha256 > gas.sha256
test "$(wc -l < gas.sha256)" -eq 4
sha256sum -c --status gas.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE "$python" -B tests/check_qumond_parent_step.py "$ic/ics_qumond/level_008" > effective_namelist_paths.txt
printf '%s\n' 'purpose=matched gas evolution, z49, adiabatic, zero external field, AMR 4/5, 2 and 4 steps' \
    'noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000' \
    'expected full dumps and backups=0 bytes=0 reserve=2 GiB for optional build, diagnostics and restricted ICs' "free_bytes=$free" > output_policy.txt
echo "mode=$mode" >> output_policy.txt
dirs=(newtonian qumond newtonian_half qumond_half)
for dir in "${dirs[@]}"; do
    grep -Fxq "$root/$dir/effective.nml" effective_namelist_paths.txt
    for setting in cosmo=.true. hydro=.true. poisson=.true. pic=.false. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
        noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 levelmin=4 levelmax=5 \
        cooling=.false. metal=.false. rt=.false. sink=.false. eps_star=0. t_star=0. dust_mass_enabled=.false. g_ext_mond=0.,0.,0.; do
        grep -Fxq " $setting" "$dir/effective.nml"
    done
done
cat output_policy.txt effective_namelist_paths.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
module list > modules.txt 2>&1
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ $mode == --velocity ]]; then
    mpiifx --version > compiler.txt
    source "$root/build.sh"
    build_solver
    cp "$exe" ramses_final3d
    extra_inputs+=(compiler.txt modules.txt build_options.txt hydro_object.sha256)
fi
sha256sum ic*/ic_* */effective.nml tests/* ramses_final3d job.sbatch revision.txt normalization.json gas.sha256 output_policy.txt effective_namelist_paths.txt "${extra_inputs[@]}" > inputs.sha256
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_GRAVITY_KICKS=1
unset RAR_QUMOND_EMPTY_PIC RAR_QUMOND_STELLAR_PIC RAR_NATIVE_PARTICLE_ROLE RAR_NATIVE_PARTICLE_CLOUD_WIDTH
unset RAR_GLOBAL_INVENTORY RAR_COOLING_COMMIT_LEDGER
unset RAR_QUMOND_STELLAR_SOURCES RAR_QUMOND_SINK_SOURCES RAR_QUMOND_COMPOSITE_CONTINUUM RAR_QUMOND_COMPOSITE_REGRID
for dir in "${dirs[@]}"; do
    if [[ "$dir" == *_half ]]; then export RAR_QUMOND_EVOLVE_DT=0.01; else export RAR_QUMOND_EVOLVE_DT=0.02; fi
    (cd "$dir" && srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$root/ramses_final3d" effective.nml > run.log 2>&1)
    grep -Fq 'Run completed' "$dir/run.log"
    if grep -Eiq 'failed to converge|NaN/Inf detected|QUMOND composite publication failed|FATAL:|ERROR:' "$dir/run.log" ||
       compgen -G "$dir/output_*" >/dev/null || compgen -G "$dir/backup_*" >/dev/null; then
        touch FAILED
        exit 1
    fi
done
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE "$python" -B tests/check_qumond_parent_step.py "$verify" "$ic/ics_qumond/level_008" > summary.json
sha256sum -c --status gas.sha256
sha256sum -c --status inputs.sha256
if [[ $mode == --velocity ]]; then extra_outputs=(*/initial_gas.tsv); fi
sha256sum summary.json "${extra_outputs[@]}" */run.log */composite_*.tsv */gravity_kicks_*.tsv > results.sha256
sha256sum -c --status results.sha256
echo PARENT_STEP_VERIFIED > COMPLETE
