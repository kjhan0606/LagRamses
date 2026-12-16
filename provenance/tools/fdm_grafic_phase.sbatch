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
signed=0
sync_run=
density_args=()
force_args=()
steps=0
period=1000000000
schedule='0.05'
redshift=19
template=tests/fdm_grafic_phase.nml
times='1.0d100'
purpose='initial FDM phase'
case "${2:-}" in
    "") ;;
    --signed|--signed-force|--direct-count|--direct-synchronous|--direct-count-force|--direct-synchronous-force|--direct-synchronous-refresh|--direct-count-refresh)
        signed=1
        if [[ $2 == *-force || $2 == *-refresh ]]; then
            expected_args=7
            if [[ $2 == --direct-count-* ]]; then expected_args=8; fi
            [[ $# == "$expected_args" && $6 =~ ^[1-9][0-9]*$ && $7 =~ ^[0-9a-f]{64}$ ]]
            steps=1
            if [[ $2 == *-refresh ]]; then steps=2; fi
            period=1
            times='1.0d100,1.0d100'
            force_args=(--signed)
            if [[ $2 == --direct-count-* ]]; then
                [[ $8 =~ ^[1-9][0-9]*$ ]]
                sync_run=$base/runs/fdm_grafic_phase_$8
                marker=FDM_DIRECT_SYNCHRONOUS_FORCE_VERIFIED
                if (( steps == 2 )); then marker=FDM_DIRECT_SYNCHRONOUS_TWO_INTERVAL_REPLAY_VERIFIED; fi
                (cd "$sync_run" && test ! -e FAILED &&
                    grep -Fxq "$marker" COMPLETE &&
                    sha256sum -c --status inputs.sha256 results.sha256)
                force_args+=(--sync-run "$sync_run")
            fi
        else
            [[ $# == 5 ]]
        fi
        [[ $3 =~ ^[1-9][0-9]*$ && $4 =~ ^(19|49|99)$ && $5 =~ ^[0-9a-f]{40}$ ]]
        transfer=$base/analysis/fdm_transfers_$3
        redshift=$4
        fixture=(--signed --mode 2 -3 6)
        purpose="signed lagCAMB gas and FDM modes at initialization"
        if [[ $2 == --direct-* ]]; then
            density=${2#--direct-}
            density=${density%-force}
            density_args=(--direct-density "${density%-refresh}")
            purpose="direct lagCAMB ${2#--direct-} density and Newtonian velocities at initialization"
        fi
        ;;
    --coherent) fixture=(--coherent); purpose="matched gas and FDM phases at initialization" ;;
    --mixed) fixture=(--mixed) ;;
    --force|--rebuild-force|--refresh)
        fixture=(--mixed)
        steps=1
        period=1
        schedule='0.05,1.1'
        times='1.0d100,1.0d100'
        purpose='initial FDM phase and first gravity solve, second dump at coarse step one'
        if [[ $2 == --refresh ]]; then
            [[ $# == 4 && $3 =~ ^[1-9][0-9]*$ && $4 =~ ^[0-9a-f]{64}$ ]]
            steps=2
            purpose='initial FDM phase and two force and wave updates with separate stale source controls'
        fi
        ;;
    *) echo "Expected optional --direct-count-force, --direct-synchronous-force or --direct-synchronous-refresh or --direct-count-refresh with signed-force arguments (append SYNC_JOB for count), --direct-count or --direct-synchronous TRANSFER_JOB REDSHIFT CAMB_REVISION, --signed-force TRANSFER_JOB REDSHIFT CAMB_REVISION BUILD_JOB SHA256, --signed TRANSFER_JOB REDSHIFT CAMB_REVISION, --coherent, --mixed, --force, --rebuild-force or --refresh BUILD_JOB SHA256" >&2; exit 2 ;;
esac
build=$base/runs/qumond_cosmo_step_1607453
binary=$build/source/bin/ramses_final3d
binary_revision=a7edc4a242ef15f7f5792726494034b240dedde2
binary_digest=a549046e103e215b1c9da60318d4a3da1e49d3a34f6e74acf63feba967a3efbf
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/fdm_grafic_phase.sbatch")
rebuild=0
if [[ ( $signed == 1 && $steps -gt 0 ) || "${2:-}" == --rebuild-force || "${2:-}" == --refresh ]]; then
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
git -C "$repo" archive "$revision" tests/{fdm_grafic_phase.nml,prepare_fdm_signed.py,prepare_fdm_grafic_phase.py,check_fdm_grafic_phase.py,check_grafic_zoom_reader.py,check_fdm_first_force.py,check_fdm_wave_step.py,check_fdm_clock.py,check_fdm_refresh.py} \
    provenance/tools/{analyze_qumond_spherical_reference.py,fdm_phase_velocity_response.py,rar_uniform_cpu_build.sh} | tar -xf -
cp "$0" job.sbatch
printf '%s\n' "$revision" > analysis_revision.txt
printf '%s\n' "$binary_revision" > binary_revision.txt
extra_inputs=()
if [[ -n ${sync_run:-} ]]; then
    printf '%s\n' "$sync_run" > sync_path.txt
    if (( steps == 1 )); then cmp analysis_revision.txt "$sync_run/analysis_revision.txt"; fi
fi
if (( signed )); then
    test ! -e "$transfer/FAILED"
    grep -Fxq FDM_TRANSFER_TESTS_COMPLETE "$transfer/COMPLETE"
    grep -Fxq "lagCAMB $5" "$transfer/revisions.txt"
    (cd "$transfer" && sha256sum -c --status artifacts.sha256)
    reports=(reader_modes.json density_frames.json coordinate_counts.json gravity_sources.json)
    cp "$transfer/signed_z$redshift.npz" .
    cp "$transfer/revisions.txt" transfer_revisions.txt
    cp "$transfer/artifacts.sha256" transfer.sha256
    for report in "${reports[@]}"; do
        cp "$transfer/$report" .
        awk -v name="$report" '$2==name' transfer.sha256 | sha256sum -c --status
    done
    grep -E "^[0-9a-f]{64}  signed_z$redshift[.]npz$" transfer.sha256 | sha256sum -c --status
    schedule=$(env -u LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -B \
        tests/prepare_fdm_signed.py "$root" "signed_z$redshift.npz" --redshift "$redshift" --oblique --continuity reader_modes.json "${density_args[@]}")
    if (( steps )); then
        schedule="$schedule,1.1"
        purpose="lagCAMB ${density_args[1]:-interpolated} force and wave replay over $steps interval(s)"
    fi
    template=signed.nml
    printf '%s\n' "$transfer" > transfer_path.txt
    extra_inputs=("${reports[@]}" signed_modes.json "$template" "signed_z$redshift.npz" transfer_revisions.txt transfer.sha256 transfer_path.txt)
fi
if [[ -n $sync_run ]]; then extra_inputs+=(sync_path.txt); fi
dumps=$((steps+1))
# Periodic dumps do not consume the unreachable aout sentinel.
scheduled=$dumps
if (( steps == 2 )); then scheduled=2; fi
sed -e "s/^ nstepmax=.*/ nstepmax=$steps/" -e "s/^ foutput=.*/ foutput=$period/" \
    -e "s/^ noutput=.*/ noutput=$scheduled/" -e "s/^ aout=.*/ aout=$schedule/" \
    -e "s/^ tout=.*/ tout=$times/" "$template" > effective.nml
printf '%s\n' "effective_namelist=$root/effective.nml" "purpose=$purpose" \
    "nstepmax=$steps; noutput=$scheduled; aout=$schedule; tout=$times; foutput=$period; fbackup=1000000000" \
    "initial z=$redshift; dumps=$dumps; estimate=8 MiB each, $((8*dumps)) MiB total; cap=32 MiB each; minimum free space=$((1+rebuild)) GiB" \
    "free_bytes=$free_bytes" > output_policy.txt
cat output_policy.txt
for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'poisson=.true.' 'use_fdm=.true.' \
    'use_mond=.false.' 'use_fftw=.true.' 'fdm_use_hjm=.false.' 'fdm_split_order=2' 'levelmin=5' 'levelmax=5' \
    'sink=.false.' 'rt=.false.' "radiation_transport='none'" 'dust_mass_enabled=.false.' \
    'metal=.false.' 'eps_star=0.0' 'nsubcycle=1' 'm_axion=1.0d-22' 'cooling=.false.' "nstepmax=$steps" "noutput=$scheduled" "aout=$schedule" "tout=$times" \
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
    if (( signed || steps == 2 )); then
        echo 'Reuse the verified full CPU executable without a source checkout.' | tee -a output_policy.txt
        mkdir -p source/bin
    else
        echo 'Reserve 2 GiB including isolated checkout and diagnostics.' | tee -a output_policy.txt
        git clone --quiet --shared --no-checkout "$repo" source
        git -C source checkout --quiet --detach "$revision"
    fi
    mpiifx --version > compiler.txt
    source "$root/provenance/tools/rar_uniform_cpu_build.sh"
    if (( signed )); then
        reuse_full_cpu_solver "$6" "$7"
        cp executable_revision.txt binary_revision.txt
    elif (( steps == 2 )); then
        reuse_full_cpu_solver "$3" "$4"
        cp executable_revision.txt binary_revision.txt
    else
        build_solver
    fi
    binary=$exe
    binary_digest=$(sha256sum "$binary" | cut -d ' ' -f1)
fi
cp "$binary" ./ramses_final3d
printf '%s  %s\n' "$binary_digest" ramses_final3d > executable.sha256
if (( ! signed )); then
    env -u LD_LIBRARY_PATH "$python" -B tests/prepare_fdm_grafic_phase.py "$root" "${fixture[@]}"
elif (( ! steps )); then
    cmp signed.nml effective.nml
else
    diff -I '^ \(nstepmax\|noutput\|aout\|tout\|foutput\)=' signed.nml effective.nml
fi
sha256sum -c --status executable.sha256
sha256sum effective.nml ic/ic_* "${extra_inputs[@]}" > inputs.sha256
if [[ -n $sync_run ]]; then
    for item in transfer.sha256 transfer_path.txt executable.sha256 effective.nml ic/ic_vel{b,c}{x,y,z}; do
        cmp "$item" "$sync_run/$item"
    done
fi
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
if (( steps == 1 )); then
    env -u LD_LIBRARY_PATH "$python" -B tests/check_fdm_first_force.py "$root" "${force_args[@]}" > force.json
    results+=(force.json)
    grep -Eq "split_order= *2" run.log
fi
env -u LD_LIBRARY_PATH "$python" -B tests/check_fdm_grafic_phase.py "$root" 1e-22 --mode 1 0 0 --mode 0 0 8 --velocity-bands "${fixture[@]}" > summary.json
if (( steps == 2 )); then
    grep -Eq "split_order= *2" run.log
    refresh_args=()
    if (( signed )); then refresh_args=(--signed); fi
    if [[ -n $sync_run ]]; then refresh_args+=(--sync-run "$sync_run"); fi
    env -u LD_LIBRARY_PATH "$python" -B tests/check_fdm_refresh.py "$root" "${refresh_args[@]}" > refresh.json
    results+=(refresh.json executable_revision.txt executable_origin.txt)
elif (( steps == 1 )); then
    env -u LD_LIBRARY_PATH "$python" -B tests/check_fdm_wave_step.py "$root" > wave_step.json
    results+=(wave_step.json)
    if (( rebuild )); then
        env -u LD_LIBRARY_PATH "$python" -B tests/check_fdm_clock.py run.log --levelmin 5 --steps "$steps" > clock.json
        results+=(clock.json)
        if (( signed )); then results+=(executable_revision.txt executable_origin.txt); fi
    fi
fi
sha256sum -c --status inputs.sha256
sha256sum "${results[@]}" > results.sha256
if (( steps == 1 )); then grep -Fq '"clock": "elapsed_interval"' wave_step.json; fi
if (( ${#fixture[@]} )); then
    grep -Fq '"initial_density"' summary.json
fi
if [[ ${2:-} == --direct-count-refresh ]]; then
    (cd "$sync_run" && sha256sum -c --status inputs.sha256 results.sha256)
    grep -Fq '"paired_intervals"' refresh.json
    printf '%s\n' FDM_DIRECT_COUNT_TWO_INTERVAL_REPLAY_VERIFIED > COMPLETE
    exit 0
fi
if [[ ${2:-} == --direct-synchronous-refresh ]]; then
    grep -Fq '"density_convention": "direct_synchronous"' refresh.json
    printf '%s\n' FDM_DIRECT_SYNCHRONOUS_TWO_INTERVAL_REPLAY_VERIFIED > COMPLETE
    exit 0
fi
if (( ${#density_args[@]} )); then
    stage=PHASE
    if [[ -n ${sync_run:-} ]]; then
        (cd "$sync_run" && sha256sum -c --status inputs.sha256 results.sha256)
        grep -Fq '"paired_shift"' force.json
    fi
    if (( steps )); then
        stage=FORCE
        grep -Fq "\"density_convention\": \"direct_${density_args[1]}\"" force.json
    fi
    printf 'FDM_DIRECT_%s_%s_VERIFIED\n' "${density_args[1]^^}" "$stage" > COMPLETE
    exit 0
fi
if (( signed && steps )); then
    printf 'FDM_SIGNED_FORCE_VERIFIED\n' > COMPLETE
    exit 0
fi
printf 'FDM_SIGNED_PHASE_VERIFIED\n' > COMPLETE
