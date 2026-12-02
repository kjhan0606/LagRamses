#!/bin/bash
#SBATCH --job-name=rar-ddo154-fixed-field
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_fixed_field_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_fixed_field_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0

project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/rar_ic_density_diag_20261111
source=provenance/results/ddo154_fixed_source_inputs_20261202
revision=${1:?Pass the committed full RAR Git revision}
shift
run_name=ddo154_fixed_field
mode_arguments=()
case_count=2
variant=reference
grid=reference
usage() {
    printf 'usage: %s FULL_GIT_REVISION [--external-fields] [--baryon-variant {ml070|thick_hi}] [--grid {64kpc512|32kpc256}]\n' "$0" >&2
    exit 2
}
while [[ $# -gt 0 ]]; do
    case "$1" in
        --external-fields)
            run_name=ddo154_external_fields
            mode_arguments=(--external-fields)
            case_count=6
            shift
            ;;
        --baryon-variant)
            [[ "$variant" == reference && ( "${2:-}" == ml070 || "${2:-}" == thick_hi ) ]] || usage
            variant=$2
            shift 2
            ;;
        --grid)
            [[ "$grid" == reference && ( "${2:-}" == 64kpc512 || "${2:-}" == 32kpc256 ) ]] || usage
            grid=$2
            shift 2
            ;;
        *) usage ;;
    esac
done
contract_source=$source
stellar_source=$source
if [[ "$variant" != reference ]]; then
    run_name=${run_name}_${variant}
    contract_source=$source/variants/$variant
    if [[ "$variant" == ml070 ]]; then stellar_source=$contract_source; fi
fi
box_kpc=64
level=8
free_min=$((64*1024**3))
dump_budget=$((6*1024**3))
expected_dump_bytes=3585642320
case "$grid" in
    64kpc512)
        level=9
        free_min=$((256*1024**3))
        dump_budget=$((36*1024**3))
        expected_dump_bytes=28684370544
        ;;
    32kpc256) box_kpc=32 ;;
esac
if [[ "$grid" != reference ]]; then run_name=${run_name}_${grid}; fi
if [[ "$level" -eq 9 && "${SLURM_MEM_PER_NODE:-0}" -lt 196608 ]]; then
    printf 'The CPU 512^3 run and readback require a 192 GiB allocation.\n' >&2
    exit 2
fi
grid_arguments=(--level "$level" --box-kpc "$box_kpc")
root=$base/runs/${run_name}_${SLURM_JOB_ID:?}
binary_revision=632d466645a66dabb79f8349cd7a8b0224cbeefa
binary_sha=1f9b29d95bfbc2e5c7f83948a6d2cd011640366c3ad493178c562c65d5fab4e5
python=/home/kjhan/miniconda3/bin/python3

test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"
cmp -s "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo154_fixed_field.sbatch")
test -f "$build/COMPLETE"
grep -Fxq "commit $binary_revision" "$build/source.txt"
free_bytes=$(df -B1 "$base" | awk 'END {print $4}')
test "$free_bytes" -ge "$free_min"
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cp "$0" "$root/job.sbatch"
cp -p "$build/ramses_final3d" "$root/"
printf '%s  %s\n' "$binary_sha" "$root/ramses_final3d" | sha256sum -c --status
printf '%s\n' "$revision" > "$root/source_revision.txt"
printf '%s\n' "$binary_revision" > "$root/binary_revision.txt"
git -C "$repo" show "$revision:$stellar_source/star_profile_code.dat" > "$root/star_profile_code.dat"
git -C "$repo" show "$revision:$source/hi_profile_code.dat" > "$root/hi_profile_code.dat"
git -C "$repo" show "$revision:$contract_source/source_contract.json" > "$root/source_contract.json"
for file in ddo154_fixed_field.nml.in ddo154_fixed_field.py ddo154_prepare_fixed_source.py ddo154_hi_force.py \
    analyze_qumond_spherical_reference.py analyze_qumond_source_diagnostic.py; do
    git -C "$repo" show "$revision:provenance/tools/$file" > "$root/$file"
done
cp -p "$project/data/sparc/MassModels_Lelli2016c.mrt" "$root/"
cp -p "$project/data/sparc/SPARC_Lelli2016c.mrt" "$root/"
cp -p "$project/data/littlethings/iorio2017/ddo154_onlinetab.txt" "$root/"
git -C "$repo" show "$revision:provenance/results/ddo154_littlethings_inputs_20261202/cb1989_table6.csv" > "$root/cb1989_table6.csv"
printf '%s  %s\n' \
    9108994b12cc401b94a1768beca61c53ec354779385c9c9cc571049f3043244c MassModels_Lelli2016c.mrt \
    5aa0501f6b0d881fa579030e315e7b5b6ef561a5bd3a07472f9929c7e5728243 SPARC_Lelli2016c.mrt \
    203c7398ea8b0eee70d5d8d2855595e543512d5cf14d751f290b1376c73b5853 ddo154_onlinetab.txt > "$root/observations.sha256"
(cd "$root" && sha256sum cb1989_table6.csv >> observations.sha256)
(cd "$root" && sha256sum -c observations.sha256 --status)
printf 'purpose=fixed-source noncosmological CPU FFTW field comparison\ncases=%s\nbaryon_variant=%s\nbox_kpc=%s\nmesh=%s^3\n' \
    "$case_count" "$variant" "$box_kpc" "$((2**level))" > "$root/output_policy.txt"
printf 'nstepmax=1; noutput=1; aout=1.1; tout=1.0d100; foutput=1; fbackup=1000000000\nexpected_dump_per_case=1; snapshot_scale_factor=1\n' >> "$root/output_policy.txt"
printf 'observed_comparable_dump_bytes=%s\nper_dump_budget_bytes=%s\ntotal_dump_budget_bytes=%s\nfree_bytes_before=%s\n' \
    "$expected_dump_bytes" "$dump_budget" "$((case_count*dump_budget))" "$free_bytes" >> "$root/output_policy.txt"

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
env -u LD_LIBRARY_PATH "$python" "$root/ddo154_fixed_field.py" "$root" \
    --render "$root/ddo154_fixed_field.nml.in" "${mode_arguments[@]}" "${grid_arguments[@]}"
cmp -s "$root/newtonian/effective.nml" \
    <(sed 's/^ use_mond=.true.$/ use_mond=.false./' "$root/qumond/effective.nml")
mapfile -t models < "$root/cases.txt"
test "${#models[@]}" -eq "$case_count"
for model in "${models[@]}"; do
    if [[ "$model" == qumond_* ]]; then
        cmp -s "$root/qumond/effective.nml" \
            <(sed 's/^ g_ext_mond=.*/ g_ext_mond=0.0,0.0,0.0/' "$root/$model/effective.nml")
    fi
    cat "$root/$model/effective_namelist_path.txt"
done
for model in "${models[@]}"; do
    case_dir=$root/$model
    cp -p "$root/"{star_profile_code.dat,hi_profile_code.dat} "$case_dir/"
    (cd "$case_dir" && sha256sum effective.nml star_profile_code.dat hi_profile_code.dat > inputs.sha256)
    (
        cd "$case_dir"
        unset RAMSES_QUMOND_SOURCE_DIAG
        if [[ "$model" == qumond* ]]; then export RAMSES_QUMOND_SOURCE_DIAG=1; fi
        srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$root/ramses_final3d" effective.nml > run.log 2>&1
    )
    for marker in 'Run completed' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE'; do
        grep -Fq "$marker" "$case_dir/run.log"
    done
    if [[ "$model" == qumond* ]]; then grep -Fq 'full QUMOND with phantom density' "$case_dir/run.log"; fi
    if [[ "$model" == qumond_* ]]; then grep -Fq 'g_ext = (' "$case_dir/run.log"; fi
    if grep -Eiq 'ERROR:|FATAL:|Aborting|failed to converge|NaN/Inf detected|NaN detected|GRID_(CAPACITY_FIXED|GROW)' "$case_dir/run.log"; then
        exit 1
    fi
    test "$(find "$case_dir" -maxdepth 1 -type d -name 'output_[0-9]*' | wc -l)" -eq 1
    test -f "$case_dir/output_00001/COMPLETE"
    test "$(stat -c %s "$case_dir/output_00001/data_00001.h5")" -le "$dump_budget"
    if compgen -G "$case_dir/backup_[0-9]*" >/dev/null; then exit 1; fi
    (cd "$case_dir" && sha256sum -c inputs.sha256 --status)
done

env -u LD_LIBRARY_PATH OMP_NUM_THREADS=1 "$python" "$root/ddo154_fixed_field.py" "$root" \
    --angular-radii "$root/cb1989_table6.csv" --catalogue "$root/SPARC_Lelli2016c.mrt" \
    "${mode_arguments[@]}" "${grid_arguments[@]}"
(
    cd "$root"
    find . -type f ! -name artifacts.sha256 ! -path './COMPLETE' -print0 | sort -z | xargs -0 sha256sum > artifacts.sha256
    sha256sum -c artifacts.sha256 --status
)
printf 'FIELD_COMPARISON_COMPLETE\n' > "$root/COMPLETE"
