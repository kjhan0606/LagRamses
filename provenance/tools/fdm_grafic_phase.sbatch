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
case "${2:-}" in
    "") ;;
    --mixed) fixture=(--mixed) ;;
    *) echo "Expected optional --mixed" >&2; exit 2 ;;
esac
build=$base/runs/qumond_cosmo_step_1607453
binary=$build/source/bin/ramses_final3d
binary_revision=a7edc4a242ef15f7f5792726494034b240dedde2
binary_digest=a549046e103e215b1c9da60318d4a3da1e49d3a34f6e74acf63feba967a3efbf
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/fdm_grafic_phase.sbatch")
test "$(cat "$build/revision.txt")" = "$binary_revision"
printf '%s  %s\n' "$binary_digest" "$binary" | sha256sum -c --status
free_bytes=$(df -B1 --output=avail "$base" | tail -1)
test "$free_bytes" -ge 1073741824

root=$base/runs/fdm_grafic_phase_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
git -C "$repo" archive "$revision" tests/{fdm_grafic_phase.nml,prepare_fdm_grafic_phase.py,check_fdm_grafic_phase.py,check_grafic_zoom_reader.py} \
    provenance/tools/{analyze_qumond_spherical_reference.py,fdm_phase_velocity_response.py} | tar -xf -
cp "$0" job.sbatch
printf '%s\n' "$revision" > analysis_revision.txt
printf '%s\n' "$binary_revision" > binary_revision.txt
cp "$binary" ./ramses_final3d
printf '%s  %s\n' "$binary_digest" ramses_final3d > executable.sha256
sha256sum -c --status executable.sha256
cp tests/fdm_grafic_phase.nml effective.nml
printf '%s\n' "effective_namelist=$root/effective.nml" 'purpose=FDM phase check in a saved, unevolved wave' \
    'nstepmax=0; noutput=1; aout=0.05 (z=19); tout=1e100; foutput=fbackup=1000000000' \
    'one initial snapshot; estimate=8 MiB; output cap=32 MiB; minimum free space=1 GiB' \
    "free_bytes=$free_bytes" > output_policy.txt
cat output_policy.txt
for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'poisson=.true.' 'use_fdm=.true.' \
    'use_mond=.false.' 'use_fftw=.true.' 'fdm_use_hjm=.false.' 'levelmin=5' 'levelmax=5' \
    'cooling=.false.' 'nstepmax=0' 'noutput=1' 'aout=0.05' 'tout=1.0d100' \
    'foutput=1000000000' 'fbackup=1000000000' 'abort_on_mg_nonconvergence=.true.'; do
    grep -Fxq " $setting" effective.nml
done

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
module list > modules.txt 2>&1
cmp modules.txt "$build/modules.txt"
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
unset RAR_QUMOND_STAGE_HISTORY RAR_QUMOND_COMPOSITE_PUBLISH RAR_QUMOND_COMPOSITE_EVOLVE RAR_QUMOND_COMPOSITE_REGRID
python=/home/kjhan/miniconda3/bin/python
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
test "$(find . -maxdepth 1 -type d -name 'output_[0-9]*' | wc -l)" -eq 1
test -z "$(find . -maxdepth 1 -type d -name 'backup_[0-9]*' -print -quit)"
test -f output_00001/COMPLETE
test "$(stat -c %s output_00001/data_00001.h5)" -le "$((32*1024**2))"
env -u LD_LIBRARY_PATH "$python" -B tests/check_fdm_grafic_phase.py "$root" 1e-22 --mode 1 0 0 --mode 0 0 8 --velocity-bands "${fixture[@]}" > summary.json
sha256sum -c --status inputs.sha256
sha256sum run.log summary.json output_00001/{info_00001.txt,data_00001.h5} > results.sha256
if (( ${#fixture[@]} )); then
    grep -Fq '"initial_density"' summary.json
fi
printf 'FDM_SIGNED_PHASE_VERIFIED\n' > COMPLETE
