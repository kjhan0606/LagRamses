#!/bin/bash
#SBATCH --job-name=rar-fdm-spatial
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_spatial_conv_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_spatial_conv_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
mode=${2:-frames}
case "$mode" in
    frames) cases=(synchronous count) ;;
    nonlinear) cases=(positive negative) ;;
    *) exit 2 ;;
esac
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_spatial_convergence.sbatch")
sync=$base/runs/fdm_grafic_phase_1764758
count=$base/runs/fdm_grafic_phase_1764826
temporal=$base/runs/fdm_timestep_convergence_1765033
for run in "$sync" "$count"; do
    (cd "$run"; sha256sum --strict --status -c inputs.sha256 executable.sha256)
done
(cd "$temporal"; grep -Fxq FDM_TIMESTEP_CONVERGENCE_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cmp "$sync/ramses_final3d" "$count/ramses_final3d"
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -ge 17179869184
root=$base/runs/fdm_spatial_convergence_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/{check_fdm_clock,check_fdm_grafic_phase,check_grafic_zoom_reader}.py \
    provenance/tools/{fdm_spatial_convergence,fdm_nonlinear_force,fdm_timestep_convergence,fdm_phase_velocity_response,analyze_qumond_spherical_reference}.py | tar xf -
end=0.012277424405233901
printf '%s\n' "Free bytes=$free. Two frames on both 64 and 128 cubed. Start z=99, end a=$end." \
    'noutput=2, aout=0.009899999778717757,0.012277424405233901. The first threshold writes the initial state.' \
    'No periodic outputs or backups. Eight new outputs total, estimated 2.1 GiB and capped at 3 GiB.' \
    'Each 64 cubed output is capped at 96 MiB and each 128 cubed output at 672 MiB.' > output_policy.txt
if [[ "$mode" == nonlinear ]]; then
    printf '%s\n' 'Use opposite signs with magnitude 1000 times the signed synchronous transfer amplitudes.' >> output_policy.txt
fi
sha256sum "$temporal"/{inputs.sha256,artifacts.sha256} "$sync"/{inputs.sha256,executable.sha256,signed_modes.json} \
    "$count"/{inputs.sha256,executable.sha256,signed_modes.json} job.sbatch revision.txt > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 RAR_FDM_CLOCK=1 PYTHONPATH=$root/tests
python=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$root/provenance/tools/fdm_spatial_convergence.py")
case_dirs=()
for frame in "${cases[@]}"; do
    parent=$sync
    if [[ "$frame" == count ]]; then parent=$count; fi
    scale=1
    if [[ "$frame" == positive ]]; then scale=1000; fi
    if [[ "$frame" == negative ]]; then scale=-1000; fi
    deck_frame=$frame
    if [[ "$mode" == nonlinear ]]; then deck_frame=synchronous; fi
    if [[ "$mode" == frames ]]; then
        mkdir -p "fixture_$frame/ic"
        "${python[@]}" init "$parent" "fixture_$frame" 32
    fi
    for n in 64 128; do
        path=$root/${frame}_$n
        case_dirs+=("${frame}_$n")
        mkdir -p "$path/ic"
        "${python[@]}" init "$parent" "$path" "$n" --amplitude-scale "$scale"
        level=6
        grids=60000
        cap=100663296
        if ((n == 128)); then level=7; grids=360000; cap=704643072; fi
        sed -e "s/^ levelmin=5$/ levelmin=$level/" -e "s/^ levelmax=5$/ levelmax=$level/" \
            -e "s/^ ngridtot=10000$/ ngridtot=$grids/" -e 's/^ nstepmax=128$/ nstepmax=256/' \
            "$temporal/${deck_frame}_0.003125/effective.nml" > "$path/effective.nml"
        for setting in "levelmin=$level" "levelmax=$level" "ngridtot=$grids" 'nstepmax=256' \
            'aexp_step_limit=0.003125' 'match_aout=.true.' 'noutput=2' "aout=0.009899999778717757,$end" \
            'tout=1.0d100,1.0d100' 'foutput=1000000000' 'fbackup=1000000000' \
            'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'poisson=.true.' 'use_fftw=.true.' \
            'use_fdm=.true.' 'fdm_use_hjm=.false.' 'm_axion=1.0d-22' 'sink=.false.' \
            'cooling=.false.' 'metal=.false.' 'dust_mass_enabled=.false.' 'rt=.false.'; do
            grep -Fxq " $setting" "$path/effective.nml"
        done
        printf 'effective_namelist=%s cap_bytes=%s\n' "$path/effective.nml" "$cap" >> output_policy.txt
    done
done
sha256sum output_policy.txt provenance/tools/*.py tests/*.py >> inputs.sha256
for path in "${case_dirs[@]}"; do
    sha256sum "$path"/{effective.nml,ic/ic_*} >> inputs.sha256
done
cat output_policy.txt
for n in 64 128; do
    for frame in "${cases[@]}"; do
        (
            cd "${frame}_$n"
            cap=100663296
            if ((n == 128)); then cap=704643072; fi
            srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores \
                "$sync/ramses_final3d" effective.nml > run.log 2>&1
            grep -Fq 'Run completed' run.log
            grep -Fq 'FFT direct solve DONE' run.log
            if grep -Eiq 'FDM WARNING|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
            test "$(find . -maxdepth 1 -type d -name 'output_[0-9]*' | wc -l)" -eq 2
            test -z "$(find . -maxdepth 1 -name 'backup_[0-9]*' -print -quit)"
            for number in 00001 00002; do
                test -f "output_$number/COMPLETE"
                test "$(stat -c %s "output_$number/data_$number.h5")" -le "$cap"
            done
        )
    done
done
if [[ "$mode" == nonlinear ]]; then
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/fdm_nonlinear_force.py \
        "$root" "$sync" "$end" > convergence.json
else
    "${python[@]}" report "$root" "$temporal" "$sync" "$end" > convergence.json
fi
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 convergence.json > artifacts.sha256
for path in "${case_dirs[@]}"; do
    sha256sum "$path"/{run.log,output_*/data_*.h5} >> artifacts.sha256
done
marker=FDM_SPATIAL_CONVERGENCE_VERIFIED
if [[ "$mode" == nonlinear ]]; then marker=FDM_NONLINEAR_FORCE_VERIFIED; fi
printf '%s\n' "$marker" > COMPLETE
