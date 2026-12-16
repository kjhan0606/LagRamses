#!/bin/bash
#SBATCH --job-name=rar-g434-heat-box
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_uniform_heat_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_uniform_heat_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pinned revision}
tool=provenance/tools/g434_uniform_heat
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
mode=${2:-baseline}
mesh=${4:-uniform}
[[ "$mesh" == uniform || "$mesh" == amr ]]
cases=(adiabatic radiative)
options=()
build=$base/builds/qumond_g434_fft_1764118
marker=G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED
case "$mode" in
    baseline) ;;
    endpoint|table|units|both)
        build_id=${3:?Pass midpoint build ID}
        [[ "$build_id" =~ ^[1-9][0-9]*$ ]]
        build=$base/builds/g434_midpoint_$build_id
        marker=G434_MIDPOINT_COOLING_RELINK_VERIFIED
        controls=$base/analysis/g434_uniform_heat_1765987
        verification=$base/analysis/g434_uniform_heat_verify_1765991
        if [[ "$mesh" == uniform ]]; then
            (cd "$verification"; grep -Fxq G434_UNIFORM_HEAT_VERIFIED COMPLETE
             sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        fi
        cases=(radiative)
        options=(--radiative-only)
        ;;
    *) exit 2 ;;
esac
(cd "$build"; grep -Fxq "$marker" COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
fine=$base/runs/qumond_g434_sources_1764616
coarse=$base/runs/qumond_g434_sources_1765335
analysis_options=()
extra_ic=()
reference_logs=()
min_free=1073741824
if [[ "$mesh" == amr ]]; then
    [[ "$mode" == endpoint || "$mode" == both ]]
    options+=(--amr)
    analysis_options+=(--amr)
    min_free=2147483648
else
    for parent in "$fine" "$coarse"; do
        (cd "$parent"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
         grep -Eq '^[a-f0-9]{64}  rank_0.log$' artifacts.sha256
         sha256sum --strict --status -c artifacts.sha256)
    done
    reference_logs=("$fine/rank_0.log" "$coarse/rank_0.log")
    analysis_options=(--zoom-logs "${reference_logs[@]}")
fi
free=$(df -B1 --output=avail "$base/analysis" | tail -1)
test "$free" -gt "$min_free"
out=$base/analysis/g434_uniform_heat_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
cp "$build/ramses_final3d" ramses_final3d
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "free_bytes=$free" "cooling_epoch=$mode" "mesh=$mesh" "binary=$build/ramses_final3d" "Nearly uniform z99 gas with a 1e-5 density wave, no PIC, sinks, star formation, metals, RT or dust." \
    "noutput=1 aout=1.1 tout=1e100 foutput=1000000000 fbackup=1000000000" \
    "One common endpoint after code time 2.04. Zero snapshots or backups." > output_policy.txt
git -C "$repo" archive "$rev" provenance/tools tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py | tar -xf -
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$py" -sB "$tool.py" prepare "$out" --template provenance/tools/qumond_directional_wave.nml.in "${options[@]}"
if [[ "$mesh" == amr ]]; then
    extra_ic=(radiative/ic5/ic_*)
elif [[ "$mode" != baseline ]]; then
    ln -s "$controls/adiabatic" adiabatic
fi
printf '%s\n' "$out"/*/*/effective.nml > effective_paths.txt
sha256sum job.sbatch ramses_final3d revision.txt output_policy.txt effective_paths.txt "$tool.py" \
    */*/effective.nml */ic4/ic_* "${extra_ic[@]}" "${reference_logs[@]}" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
if [[ "$mode" =~ ^(table|units|both)$ ]]; then export RAR_COOLING_EPOCH="$mode"; fi
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_FFT_PRECOND=1 RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1 RAR_QUMOND_GRAVITY_KICKS=1
for physics in "${cases[@]}"; do
for d in "$physics"/*/effective.nml; do
    (
        cd "$(dirname "$d")"
        case "$d" in
            */fine/*) export RAR_QUMOND_EVOLVE_DT=.085 ;;
            */coarse/*) export RAR_QUMOND_EVOLVE_DT=.170 ;;
            */finer/*) export RAR_QUMOND_EVOLVE_DT=.0425 ;;
        esac
        srun --mpi=pmi2 --ntasks=2 --cpu-bind=cores "$out/ramses_final3d" effective.nml > run.log 2>&1
        grep -Fq 'Run completed' run.log
        if [[ "$mode" =~ ^(table|units|both)$ ]]; then grep -Fq RAR_COOLING_MIDPOINT_V1 run.log; fi
        ! grep -Ei 'failed to converge|FATAL:|ERROR:|NaN/Inf detected|Too many iterations in solve_cooling' run.log
    )
done
done
test -z "$(find "$out" -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
env -u LD_LIBRARY_PATH "$py" -sB "$tool.py" analyze "$out" "${analysis_options[@]}"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 */*/run.log */*/gravity_kicks_*.tsv heating.json > artifacts.sha256
printf 'G434_UNIFORM_HEAT_VERIFIED\n' > COMPLETE
