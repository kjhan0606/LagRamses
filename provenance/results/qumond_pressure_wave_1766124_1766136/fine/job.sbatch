#!/bin/bash
#SBATCH --job-name=rar-q-pressure-wave
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_pressure_wave_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_pressure_wave_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=$1
tool=provenance/tools/qumond_pressure_wave
cmp "$0" <(git -C "$repo" show "$revision:$tool.sbatch")
if [[ -n "${2:-}" && "$2" != finest ]]; then
    [[ "$2" =~ ^[1-9][0-9]*$ ]]
    parent=$base/analysis/qumond_pressure_wave_$2
    (cd "$parent"; sha256sum --strict --status -c inputs.sha256
     test -z "$(find . -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
     for f in [45]_*/run.log; do
         grep -Fq 'Run completed' "$f"
         ! grep -Ei 'failed to converge|FATAL:|ERROR:|NaN/Inf detected' "$f"
     done)
    out=$base/analysis/qumond_pressure_wave_replay_$SLURM_JOB_ID
    mkdir "$out"
    cd "$out"
    trap 'touch FAILED' ERR
    cp "$0" job.sbatch
    printf '%s\n' "$revision" > revision.txt
    git -C "$repo" archive "$revision" provenance/tools tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py | tar -xf -
    sha256sum job.sbatch revision.txt "$tool.py" "$parent/inputs.sha256" \
        "$parent"/[45]_*/{run.log,composite_epoch_*_leaf.tsv,gravity_kicks_*.tsv} > inputs.sha256
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py" \
        analyze "$parent" --output pressure_wave.json
    sha256sum --strict --status -c inputs.sha256
    sha256sum inputs.sha256 pressure_wave.json > artifacts.sha256
    printf 'QUMOND_PRESSURE_WAVE_VERIFIED\n' > COMPLETE
    exit
fi
options=()
reference_input=()
if [[ "${2:-}" == finest ]]; then
    options=(--high-resolution)
    reference=$base/analysis/qumond_pressure_wave_replay_1766132
    (cd "$reference"; grep -Fxq QUMOND_PRESSURE_WAVE_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    reference_input=("$reference/pressure_wave.json")
fi
build=$base/builds/qumond_g434_fft_1765857
(cd "$build"; grep -Fxq G434_MPI_FFT_EXTERNAL_RECENTER_RELINK_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
free=$(df -B1 --output=avail "$base/analysis" | tail -1)
budget=2147483648
test "$free" -gt "$budget"
out=$base/analysis/qumond_pressure_wave_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
cp "$build/ramses_final3d" ramses_final3d
printf '%s\n' "$revision" > revision.txt
git -C "$repo" archive "$revision" provenance/tools tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$py" -sB "$tool.py" prepare "$out" --template provenance/tools/qumond_directional_wave.nml.in "${options[@]}"
shopt -s nullglob
printf '%s\n' "$out"/[456]_*/effective.nml > effective_paths.txt
printf '%s\n' "diagnostics_budget_bytes=$budget available_bytes=$free" \
    "Periodic z99 gas with an adiabatic perturbation, no particles, sinks, cooling, star formation, metals, RT or dust." \
    "noutput=1 aout=1.1 tout=1e100 foutput=1000000000 fbackup=1000000000 snapshots=0" > output_policy.txt
sha256sum job.sbatch ramses_final3d revision.txt "$tool.py" provenance/tools/qumond_directional_wave.nml.in \
    box_mpc_h.txt effective_paths.txt output_policy.txt ic*/ic_* [456]_*/effective.nml "${reference_input[@]}" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1
if (( ! ${#options[@]} )); then export RAR_QUMOND_GRAVITY_KICKS=1; fi
for d in [456]_*/; do
    (
        cd "$d"
        for value in 'cooling=.false.' 'hydro=.true.' 'pic=.false.' 'sink=.false.' 'rt=.false.' \
            'metal=.false.' 'dust_mass_enabled=.false.' 'noutput=1' 'aout=1.1' 'tout=1.0d100' \
            'foutput=1000000000' 'fbackup=1000000000' "riemann='hllc'"; do
            grep -Fxq " $value" effective.nml
        done
        case "$d" in
            *_coarse/) export RAR_QUMOND_EVOLVE_DT=.5 ;;
            *_fine/) export RAR_QUMOND_EVOLVE_DT=.25 ;;
        esac
        srun --mpi=pmi2 --ntasks=2 --cpu-bind=cores "$out/ramses_final3d" effective.nml > run.log 2>&1
        grep -Fq 'Run completed' run.log
        ! grep -Ei 'failed to converge|FATAL:|ERROR:|NaN/Inf detected' run.log
    )
done
test -z "$(find "$out" -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
test "$(du -sb "$out" | cut -f1)" -lt "$budget"
if (( ${#reference_input[@]} )); then options+=(--pressure-reference "${reference_input[0]}"); fi
env -u LD_LIBRARY_PATH "$py" -sB "$tool.py" analyze "$out" "${options[@]}"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 pressure_wave.json [456]_*/{run.log,composite_epoch_*_leaf.tsv,gravity_kicks_*.tsv} > artifacts.sha256
printf 'QUMOND_PRESSURE_WAVE_VERIFIED\n' > COMPLETE
