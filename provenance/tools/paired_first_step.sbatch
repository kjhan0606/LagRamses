#!/bin/bash
#SBATCH --job-name=rar-paired-step
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_step_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_step_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?full commit}
reader=${2:?completed paired reader job ID}
[[ $# == 2 && $reader =~ ^[1-9][0-9]*$ ]]
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/paired_first_step.sbatch")
parent=$base/analysis/qumond_parent_spectra_$reader
check_parent() (
    cd "$parent"
    test ! -e FAILED
    grep -Fxq PARENT_SPECTRA_COMPLETE COMPLETE
    grep -Fxq PAIRED_READER_VERIFIED READER_COMPLETE
    sha256sum --quiet -c artifacts.sha256 paired_inputs.sha256 reader.sha256
    git -C "$repo" diff --quiet "$(cat revision.txt)" "$revision" -- patch bin/Makefile tests/test_grafic_zoom_reader.f90
)
check_parent
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 4294967296
root=$base/runs/paired_step_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'if [[ ! -f COMPLETE ]]; then touch FAILED; fi' EXIT
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
printf '%s\n' "$parent" > reader_path.txt
cp "$parent/paired_inputs.sha256" .
git clone --quiet --shared --no-checkout "$repo" source
git -C source checkout --quiet --detach "$revision"
test "$(git -C source rev-parse HEAD)" = "$revision"
tools=source/provenance/tools
git -C source apply "$root/$tools/paired_step_inventory.patch"
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
module list > modules.txt 2>&1
mpiifx --version > compiler.txt
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
source "$tools/rar_uniform_cpu_build.sh"
make -C source/bin -j1 "${args[@]}" > make.log 2>&1
test -x "$exe"
for tag in paired_begin paired_end RAR_GLOBAL_INVENTORY_V1 RAR_COMPOSITE_MODEL_V1; do grep -aFq "$tag" "$exe"; done
check_python=(env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$root/source/tests" "$python" -B "$tools/paired_first_step.py")
"${check_python[@]}" stage "$parent/paired" > effective_namelist_paths.txt
free_after=$(df -B1 --output=avail "$base" | tail -1)
test "$free_after" -gt 268435456
printf '%s\n' 'purpose=first adiabatic step at z=49 on fixed levels 4/5, no stellar or AGN physics' \
 'noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000' \
 'no reachable dump or backup, expected snapshot bytes=0, diagnostic reserve=256 MiB' \
 "free_before_build=$free" "free_before_launch=$free_after" > output_policy.txt
cat output_policy.txt effective_namelist_paths.txt
sha256sum job.sbatch revision.txt reader_path.txt paired_inputs.sha256 output_policy.txt effective_namelist_paths.txt \
    compiler.txt modules.txt build_options.txt make.log "$exe" source/patch/lagRamses/amr_step.jaehyun.f90 \
    "$tools"/paired_{first_step.py,composite.py,base_source.py,initial_force.py,response.py,step_inventory.py,step_inventory.patch} source/tests/check_qumond_cosmo_step.py \
    {lcdm,newtonian,qumond}/run/effective.nml > inputs.sha256
for key in ${!RAR_@}; do unset "$key"; done
export RAR_GLOBAL_INVENTORY=1 RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
for branch in lcdm newtonian qumond; do
    sha256sum --quiet -c inputs.sha256
    (cd "$parent" && sha256sum --quiet -c "$root/paired_inputs.sha256")
    if [[ $branch != lcdm ]]; then
        export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
        export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_GRAVITY_KICKS=1 RAR_QUMOND_EVOLVE_DT=0.02
    fi
    (cd "$branch/run" && srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml > run.log 2>&1)
    if compgen -G "$branch/run/output_*" >/dev/null || compgen -G "$branch/run/backup_*" >/dev/null; then exit 1; fi
    grep -Fq 'Run completed' "$branch/run/run.log"
    if grep -Eiq 'failed to converge|FATAL:|ERROR:|NaN/Inf detected' "$branch/run/run.log"; then exit 1; fi
done
"${check_python[@]}" check > summary.json
sha256sum --quiet -c inputs.sha256
check_parent
sha256sum inputs.sha256 summary.json lcdm/run/paired_force_{4,5}.tsv {lcdm,newtonian,qumond}/run/run.log {newtonian,qumond}/run/*.tsv > results.sha256
sha256sum --quiet -c results.sha256
echo PAIRED_FIRST_STEP_CHECKED > COMPLETE
