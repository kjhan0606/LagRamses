#!/bin/bash
#SBATCH --job-name=rar-fdm-phase
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_phase_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_phase_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full RAR analysis revision}
fixture=()
steps=0
period=1000000000
schedule='0.05'
times='1.0d100'
purpose='initial FDM phase'
case "${2:-}" in
    "") ;;
    --mixed) fixture=(--mixed) ;;
    --force|--rebuild-force)
        fixture=(--mixed)
        steps=1
        period=1
        schedule='0.05,1.1'
        times='1.0d100,1.0d100'
        purpose='initial FDM phase and first gravity solve, second dump at coarse step one'
        ;;
    *) echo "Expected optional --mixed, --force or --rebuild-force" >&2; exit 2 ;;
esac
build=$base/runs/qumond_cosmo_step_1607453
binary=$build/source/bin/ramses_final3d
binary_revision=a7edc4a242ef15f7f5792726494034b240dedde2
binary_digest=a549046e103e215b1c9da60318d4a3da1e49d3a34f6e74acf63feba967a3efbf
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/fdm_grafic_phase.sbatch")
rebuild=0
if [[ "${2:-}" == --rebuild-force ]]; then
    rebuild=1
    binary_revision=$revision
else
    test "$(cat "$build/revision.txt")" = "$binary_revision"
    printf '%s  %s\n' "$binary_digest" "$binary" | sha256sum -c --status
fi
free_bytes=$(df -B1 --output=avail "$base" | tail -1)
test "$free_bytes" -ge 1073741824

root=$base/runs/fdm_grafic_phase_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
git -C "$repo" archive "$revision" tests/{fdm_grafic_phase.nml,prepare_fdm_grafic_phase.py,check_fdm_grafic_phase.py,check_grafic_zoom_reader.py,check_fdm_first_force.py,check_fdm_wave_step.py,check_fdm_clock.py} \
    provenance/tools/{analyze_qumond_spherical_reference.py,fdm_phase_velocity_response.py} | tar -xf -
cp "$0" job.sbatch
printf '%s\n' "$revision" > analysis_revision.txt
printf '%s\n' "$binary_revision" > binary_revision.txt
dumps=$((steps+1))
sed -e "s/^ nstepmax=.*/ nstepmax=$steps/" -e "s/^ foutput=.*/ foutput=$period/" \
    -e "s/^ noutput=.*/ noutput=$dumps/" -e "s/^ aout=.*/ aout=$schedule/" \
    -e "s/^ tout=.*/ tout=$times/" tests/fdm_grafic_phase.nml > effective.nml
printf '%s\n' "effective_namelist=$root/effective.nml" "purpose=$purpose" \
    "nstepmax=$steps; noutput=$dumps; aout=$schedule; tout=$times; foutput=$period; fbackup=1000000000" \
    "initial z=19; dumps=$dumps; estimate=8 MiB each, $((8*dumps)) MiB total; cap=32 MiB each; minimum free space=1 GiB" \
    "free_bytes=$free_bytes" > output_policy.txt
cat output_policy.txt
for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'poisson=.true.' 'use_fdm=.true.' \
    'use_mond=.false.' 'use_fftw=.true.' 'fdm_use_hjm=.false.' 'fdm_split_order=2' 'levelmin=5' 'levelmax=5' \
    'cooling=.false.' "nstepmax=$steps" "noutput=$dumps" "aout=$schedule" "tout=$times" \
    "foutput=$period" 'fbackup=1000000000' 'abort_on_mg_nonconvergence=.true.'; do
    grep -Fxq " $setting" effective.nml
done

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
module list > modules.txt 2>&1
if (( ! rebuild )); then cmp modules.txt "$build/modules.txt"; fi
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
unset RAR_QUMOND_STAGE_HISTORY RAR_QUMOND_COMPOSITE_PUBLISH RAR_QUMOND_COMPOSITE_EVOLVE RAR_QUMOND_COMPOSITE_REGRID
python=/home/kjhan/miniconda3/bin/python
unset RAR_FDM_CLOCK
if (( rebuild )); then
    export RAR_FDM_CLOCK=1
    test "$free_bytes" -gt 2147483648
    test "${SLURM_MEM_PER_NODE:?}" -ge 8192
    echo 'isolated CPU build, reserve 2 GiB including diagnostics' >> output_policy.txt
    git clone --quiet --shared --no-checkout "$repo" source
    git -C source checkout --quiet --detach "$revision"
    mpiifx --version > compiler.txt
    source "$root/source/provenance/tools/rar_uniform_cpu_build.sh"
    build_solver
    binary=$exe
    binary_digest=$(sha256sum "$binary" | cut -d ' ' -f1)
fi
cp "$binary" ./ramses_final3d
printf '%s  %s\n' "$binary_digest" ramses_final3d > executable.sha256
env -u LD_LIBRARY_PATH "$python" -B tests/prepare_fdm_grafic_phase.py "$root" "${fixture[@]}"
sha256sum -c --status executable.sha256
sha256sum effective.nml ic/ic_* > inputs.sha256
srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
for marker in 'Run completed' 'FDM: initial phase theta range' 'FFT direct solve DONE'; do
    grep -Fq "$marker" run.log
done
if grep -Eiq 'FDM WARNING|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then
    touch FAILED
    exit 1
fi
test "$(find . -maxdepth 1 -type d -name 'output_[0-9]*' | wc -l)" -eq "$dumps"
test -z "$(find . -maxdepth 1 -type d -name 'backup_[0-9]*' -print -quit)"
results=(run.log summary.json)
for ((i=1; i<=dumps; i++)); do
    printf -v id '%05d' "$i"
    test -f "output_$id/COMPLETE"
    test "$(stat -c %s "output_$id/data_$id.h5")" -le "$((32*1024**2))"
    results+=("output_$id/info_$id.txt" "output_$id/data_$id.h5")
done
if (( steps )); then
    env -u LD_LIBRARY_PATH "$python" -B tests/check_fdm_first_force.py "$root" > force.json
    results+=(force.json)
    grep -Eq "split_order= *2" run.log
fi
env -u LD_LIBRARY_PATH "$python" -B tests/check_fdm_grafic_phase.py "$root" 1e-22 --mode 1 0 0 --mode 0 0 8 --velocity-bands "${fixture[@]}" > summary.json
if (( steps )); then
    env -u LD_LIBRARY_PATH "$python" -B tests/check_fdm_wave_step.py "$root" > wave_step.json
    results+=(wave_step.json)
    if (( rebuild )); then
        env -u LD_LIBRARY_PATH "$python" -B tests/check_fdm_clock.py run.log --levelmin 5 --steps "$steps" > clock.json
        results+=(clock.json)
    fi
fi
sha256sum -c --status inputs.sha256
sha256sum "${results[@]}" > results.sha256
if (( steps )); then grep -Fq '"clock": "elapsed_interval"' wave_step.json; fi
if (( ${#fixture[@]} )); then
    grep -Fq '"initial_density"' summary.json
fi
printf 'FDM_SIGNED_PHASE_VERIFIED\n' > COMPLETE
