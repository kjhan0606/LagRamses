#!/bin/bash
#SBATCH --job-name=rar-fdm-time-conv
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_time_conv_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_time_conv_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
prior_job=${2:-}
limits=(0.025 0.0125)
max_steps=32
refinement_args=()
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_timestep_convergence.sbatch")
sync=$base/runs/fdm_grafic_phase_1764758
count=$base/runs/fdm_grafic_phase_1764826
audit=$base/analysis/fdm_density_frame_reaudit_1764827
(cd "$sync"; grep -Fxq FDM_DIRECT_SYNCHRONOUS_TWO_INTERVAL_REPLAY_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256 executable.sha256 results.sha256)
(cd "$count"; sha256sum --strict --status -c inputs.sha256 executable.sha256)
(cd "$audit"; grep -Fxq FDM_DIRECT_COUNT_TWO_INTERVAL_REPLAY_VERIFIED COMPLETE
 sha256sum --strict --status -c run_input.sha256 artifacts.sha256)
if [[ -n "$prior_job" ]]; then
    [[ "$prior_job" =~ ^[1-9][0-9]*$ ]]
    prior=$base/runs/fdm_timestep_convergence_$prior_job
    (cd "$prior"; grep -Fxq FDM_TIMESTEP_CONVERGENCE_VERIFIED COMPLETE
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    limits=(0.00625 0.003125)
    max_steps=128
    refinement_args=(--refined)
fi
cmp "$sync/ramses_final3d" "$count/ramses_final3d"
cmp "$sync/effective.nml" "$count/effective.nml"
end=$(awk '$1=="aexp" {printf "%.17g\n",$3}' "$sync/output_00003/info_00003.txt")
awk -v actual="$end" 'BEGIN {d=actual-0.0122774244052339; exit !(d*d < 1.e-30)}'
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 1073741824
root=$base/runs/fdm_timestep_convergence_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{analyze_qumond_spherical_reference,fdm_timestep_convergence}.py | tar xf -
printf '%s\n' "Initial z=99, final a=$end; four cases and two snapshots per case." \
    'No periodic outputs or backups. Approximately 59 MiB total, hard cap 32 MiB each.' \
    "New timestep caps: ${limits[*]}; available bytes=$free." > output_policy.txt
for frame in synchronous count; do
    for limit in "${limits[@]}"; do
        printf 'effective_namelist=%s/%s_%s/effective.nml\n' "$root" "$frame" "$limit" >> output_policy.txt
    done
done
cat output_policy.txt
sha256sum "$sync"/{inputs.sha256,executable.sha256,results.sha256} \
    "$count"/{inputs.sha256,executable.sha256} "$audit"/{run_input.sha256,artifacts.sha256} \
    job.sbatch revision.txt output_policy.txt > inputs.sha256
if [[ -n "$prior_job" ]]; then
    for frame in synchronous count; do
        for limit in 0.025 0.0125; do
            ln -s "$prior/${frame}_$limit" "${frame}_$limit"
        done
    done
    sha256sum "$prior/inputs.sha256" "$prior/artifacts.sha256" >> inputs.sha256
fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 RAR_FDM_CLOCK=1
unset RAR_QUMOND_STAGE_HISTORY RAR_QUMOND_COMPOSITE_PUBLISH RAR_QUMOND_COMPOSITE_EVOLVE RAR_QUMOND_COMPOSITE_REGRID
for frame in synchronous count; do
    parent=$sync
    if [[ "$frame" == count ]]; then parent=$count; fi
    for limit in "${limits[@]}"; do
        (
            path="${frame}_$limit"
            mkdir "$path"
            cd "$path"
            ln -s "$parent/ic" ic
            sed -e '/^ nsubcycle=1$/a\ aexp_step_limit='"$limit" \
                -e "s/^ nstepmax=2$/ nstepmax=$max_steps/" \
                -e '/^ noutput=2$/a\ match_aout=.true.' \
                -e "s/^ aout=.*,1.1$/ aout=0.009899999778717757,$end/" \
                -e 's/^ foutput=1$/ foutput=1000000000/' "$parent/effective.nml" > effective.nml
            for setting in "aexp_step_limit=$limit" "nstepmax=$max_steps" 'match_aout=.true.' \
                "aout=0.009899999778717757,$end" 'foutput=1000000000' 'fbackup=1000000000' \
                'pic=.false.' 'use_fdm=.true.' 'hydro=.true.' 'fdm_use_hjm=.false.' \
                'sink=.false.' 'metal=.false.' 'rt=.false.' 'dust_mass_enabled=.false.' 'cooling=.false.'; do
                grep -Fxq " $setting" effective.nml
            done
            srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores \
                "$parent/ramses_final3d" effective.nml > run.log 2>&1
            grep -Fq 'Run completed' run.log
            grep -Fq 'FFT direct solve DONE' run.log
            if grep -Eiq 'FDM WARNING|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
            test "$(find . -maxdepth 1 -name 'output_[0-9]*' -type d | wc -l)" -eq 2
            test -z "$(find . -maxdepth 1 -name 'backup_[0-9]*' -print -quit)"
            for number in 00001 00002; do
                test -f "output_$number/COMPLETE"
                test "$(stat -c %s "output_$number/data_$number.h5")" -le 33554432
            done
        )
    done
done
export PYTHONPATH="$root/tests"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB \
    provenance/tools/fdm_timestep_convergence.py "$root" "$sync" "$count" "${refinement_args[@]}" > convergence.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 convergence.json tests/*.py provenance/tools/*.py \
    > artifacts.sha256
for frame in synchronous count; do
    for limit in "${limits[@]}"; do
        sha256sum "${frame}_$limit"/{effective.nml,run.log,output_*/data_*.h5} >> artifacts.sha256
    done
done
printf '%s\n' FDM_TIMESTEP_CONVERGENCE_VERIFIED > COMPLETE
