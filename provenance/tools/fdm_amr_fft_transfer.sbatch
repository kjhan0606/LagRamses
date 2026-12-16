#!/bin/bash
#SBATCH --job-name=rar-fdm-fft-transfer
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_fft_transfer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_fft_transfer_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the measurement revision}
build_job=${2:?Pass the build job}
[[ "$build_job" =~ ^[1-9][0-9]*$ ]]
build=$base/builds/bimond_rational_$build_job
reference=$base/runs/fdm_amr_wave_1766056
ic_root=$base/runs/fdm_amr_temporal_1765993
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_fft_transfer.sbatch")
(cd "$build" && grep -Fxq BUILD_COMPLETE COMPLETE && sha256sum --strict --status -c payload.sha256)
binary_revision=$(awk '$1=="commit" {print $2; exit}' "$build/revision.txt")
git -C "$repo" diff --quiet "$binary_revision" "$rev" -- . ':(exclude)provenance' ':(exclude)tests'
binary=$build/ramses_final3d
(cd "$reference" && grep -Fxq FDM_AMR_WAVE_CONTROLS_MEASURED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$ic_root" && sha256sum --strict --status -c inputs.sha256)
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 536870912
root=$base/runs/fdm_amr_fft_transfer_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/{check_fdm_clock,check_fdm_interface_flux}.py \
    provenance/tools/fdm_amr_fft_transfer.py | tar -xf -
steps=12
printf '%s\n' 'All-wave and HJM-wave diagnostics on the archived fixed L6-L7 patch.' \
    "Replay the first $steps synchronous parent intervals of the archived controls." \
    'noutput=1, unreachable aout=1.1 and tout=1.0d100. Periodic output and backup counters are 1e9.' \
    'No snapshots or backups. Reuse the verified IC directories and write only compact logs and diagnostics.' \
    "Free bytes before launch: $free." > output_policy.txt
for name in all_wave hjm_wave; do
    mkdir "$name"
    ln -s "$ic_root"/{ic,ic_fine} "$name/"
    source=$reference/wave64/effective.nml
    hjm=.false.
    if [[ "$name" == hjm_wave ]]; then source=$reference/hjm_sync64/effective.nml; hjm=.true.; fi
    sed -e "s/^ nstepmax=32$/ nstepmax=$steps/" -e 's/^ noutput=2$/ noutput=1/' \
        -e 's/^ aout=.*$/ aout=1.1/' -e 's/^ tout=.*$/ tout=1.0d100/' \
        "$source" > "$name/effective.nml"
    for setting in "nstepmax=$steps" 'noutput=1' 'aout=1.1' 'tout=1.0d100' \
        'foutput=1000000000' 'fbackup=1000000000' 'abort_on_mg_nonconvergence=.true.' \
        'cosmo=.true.' 'hydro=.true.' 'ic_refmap_fixed=.true.' 'poisson=.true.' \
        'pic=.false.' 'sink=.false.' 'rt=.false.' 'metal=.false.' 'cooling=.false.' \
        "fdm_use_hjm=$hjm" 'fdm_hjm_qp=.false.' 'nsubcycle=1,1' 'fdm_kinetic=1'; do
        grep -Fxq " $setting" "$name/effective.nml"
    done
    printf 'effective=%s/%s/effective.nml\n' "$root" "$name" >> output_policy.txt
done
cat output_policy.txt
sha256sum "$build/payload.sha256" "$binary" "$reference"/{artifacts.sha256,controls.json} "$ic_root/inputs.sha256" \
    job.sbatch revision.txt output_policy.txt {all_wave,hjm_wave}/effective.nml tests/*.py provenance/tools/*.py > inputs.sha256

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 RAR_FDM_CLOCK=1 PYTHONPATH=$root/tests
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)

for name in all_wave hjm_wave; do
    (
        cd "$name"
        if [[ "$name" == all_wave ]]; then
            export RAR_FDM_FFT_REFLUX_AUDIT=1
        else
            export RAR_FDM_FLUX_AUDIT=1
        fi
        test -s ic/ic_deltab
        test -s ic_fine/ic_deltab
        srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores "$binary" effective.nml > run.log 2>&1
        grep -Fq 'Run completed' run.log
        grep -Fq 'FFT direct solve DONE' run.log
        if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
        shopt -s nullglob
        dumps=(output_[0-9]* backup_[0-9]*)
        test "${#dumps[@]}" -eq 0
    )
done
"${py[@]}" provenance/tools/fdm_amr_fft_transfer.py "$root" "$reference/controls.json" "$steps" > transfer.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 transfer.json {all_wave,hjm_wave}/run.log > artifacts.sha256
echo FDM_AMR_FFT_TRANSFER_MEASURED > COMPLETE
