#!/bin/bash
#SBATCH --job-name=rar-cosmo-quarter
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_quarter_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_quarter_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/qumond_cosmo_step_1747147
root=$base/runs/qumond_cosmo_quarter_${SLURM_JOB_ID:?}
revision=${1:?full source commit}
shift
options=()
dirs=(newtonian_quarter qumond_quarter)
if [[ $# == 1 && $1 == --zero-field ]]; then
    options=("$1")
    dirs+=(qumond_zero qumond_zero_half qumond_zero_quarter)
else
    test "$#" -eq 0
fi
archive=provenance/results/qumond_cosmo_paired_1747147
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_cosmo_quarter.sbatch")
test ! -e "$parent/FAILED"
grep -Fxq COSMO_STEP_VERIFIED "$parent/COMPLETE"
grep -Fxq 1c16c4d163b3035598ddd4fbbd2a9316728fde04 "$parent/revision.txt"
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
mkdir "$root"
cd "$root"
trap 'touch "$root/FAILED"' ERR
git -C "$repo" archive "$revision" "$archive" tests/check_grafic_zoom_reader.py \
    tests/check_qumond_cosmo_step.py tests/check_qumond_three_steps.py provenance/tools/rar_evolving_thermal.py | tar xf -
for manifest in inputs.sha256 results.sha256 executable.sha256; do
    cmp "$archive/$manifest" "$parent/$manifest"
    (cd "$parent" && sha256sum -c --status "$manifest")
done
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
cp "$parent/source/bin/ramses_final3d" .
printf '%s  ramses_final3d\n' 9f527285ea41b01111103e43a0fe6db46128dd54c2d74c10aa584d5eb5306dce | sha256sum -c --status
for level in 3 4 5; do cp -R "$parent/ic$level" .; done
grep '  ic[345]/' "$archive/inputs.sha256" | sha256sum -c --status
printf '%s\n' 'purpose=paired timestep sensitivity, 8 steps per model, z49, fixed AMR 3/4/5' \
    'noutput=1 aout=1.1 tout=1.0d100 foutput=fbackup=1000000000' \
    'expected dumps and backups=0 bytes=0 reserve=2 GiB' "free_bytes=$free" > output_policy.txt
for model in newtonian qumond; do
    dir=${model}_quarter
    mkdir "$dir"
    path=$root/$dir/effective.nml
    sed 's/^ nstepmax=4$/ nstepmax=8/' "$parent/${model}_half/effective.nml" > "$path"
    grep -Fxq ' nstepmax=8' "$path"
    sed 's/^ nstepmax=8$/ nstepmax=4/' "$path" | cmp - "$archive/${model}_half/effective.nml"
    for setting in noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 cooling=.true. hydro=.true. pic=.false.; do
        grep -Fxq " $setting" "$path"
    done
    echo "$path" >> effective_namelist_paths.txt
done
if (( ${#options[@]} )); then
    echo 'additional cases=QUMOND zero external field, 2/4/8 steps, same IC and output policy' >> output_policy.txt
    for suffix in "" _half _quarter; do
        dir=qumond_zero$suffix
        mkdir "$dir"
        path=$root/$dir/effective.nml
        original=$archive/qumond$suffix/effective.nml
        if [[ $suffix == _quarter ]]; then original=qumond_quarter/effective.nml; fi
        grep -Fxq ' g_ext_mond=0.,6d-9,0.' "$original"
        sed 's/^ g_ext_mond=.*/ g_ext_mond=0.,0.,0./' "$original" > "$path"
        sed 's/^ g_ext_mond=0\.,0\.,0\.$/ g_ext_mond=0.,6d-9,0./' "$path" | cmp - "$original"
        echo "$path" >> effective_namelist_paths.txt
    done
fi
for dir in "${dirs[@]}"; do
    for setting in cosmo=.true. poisson=.true. hydro=.true. cooling=.true. pic=.false. abort_on_mg_nonconvergence=.true. noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000; do
        grep -Fxq " $setting" "$dir/effective.nml"
    done
done
cat output_policy.txt effective_namelist_paths.txt
sha256sum ic*/ic_* */effective.nml ramses_final3d job.sbatch revision.txt > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
module list > modules.txt 2>&1
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_GRAVITY_KICKS=1 RAR_QUMOND_EVOLVE_DT=0.005
export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_COMMIT_LEDGER=1
unset RAR_QUMOND_STELLAR_SOURCES RAR_QUMOND_SINK_SOURCES RAR_QUMOND_COMPOSITE_CONTINUUM RAR_QUMOND_COMPOSITE_REGRID
for dir in "${dirs[@]}"; do
    case "$dir" in
        qumond_zero) export RAR_QUMOND_EVOLVE_DT=0.02 ;;
        qumond_zero_half) export RAR_QUMOND_EVOLVE_DT=0.01 ;;
        *) export RAR_QUMOND_EVOLVE_DT=0.005 ;;
    esac
    (cd "$dir" && srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$root/ramses_final3d" effective.nml > run.log 2>&1)
    grep -Fq 'Run completed' "$dir/run.log"
    if grep -Eiq 'failed to converge|NaN/Inf detected|QUMOND composite publication failed|FATAL:|ERROR:' "$dir/run.log" ||
       compgen -G "$dir/output_*" >/dev/null || compgen -G "$dir/backup_*" >/dev/null; then
        touch FAILED
        exit 1
    fi
done
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python3 -B tests/check_qumond_three_steps.py "$parent" "${options[@]}" > summary.json
sha256sum -c --status inputs.sha256
sha256sum summary.json */run.log */composite_*.tsv */gravity_kicks_*.tsv > results.sha256
echo QUARTER_STEP_VERIFIED > COMPLETE
