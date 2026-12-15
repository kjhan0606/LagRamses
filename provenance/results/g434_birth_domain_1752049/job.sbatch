#!/bin/bash
#SBATCH --job-name=rar-birth-Z
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_birth_domain_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_birth_domain_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g434_birth_1751952
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/lcdm_g434_birth_domain.sbatch")
(
    cd "$build"
    grep -Fxq G434_BIRTH_BUILD_COMPLETE COMPLETE
    grep -Fxq source=69e00e50631e412e6a402bef0ed4abbe8737f08e revisions.txt
    grep -Fxq adaptive=1 revisions.txt
    echo "$2  PAYLOAD.sha256" | sha256sum -c --status
    sha256sum -c --status PAYLOAD.sha256
    sha256sum -c --status physics_sources.sha256
)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/runs/g434_birth_domain_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'if [[ ! -f "$root/COMPLETE" ]]; then touch "$root/FAILED"; fi' EXIT
cp "$0" job.sbatch
cp "$build"/{revisions.txt,ramses_final3d} .
grep '  ramses_final3d$' "$build/PAYLOAD.sha256"|sha256sum -c --status
printf 'pilot=%s\npayload=%s\n' "$1" "$2" >> revisions.txt
git -C "$repo" archive "$1" provenance/tools/{lcdm_g434_birth_domain,lcdm_g434_birth_pilot,rar_native_particles}.py \
    tests/{prepare_qumond_cosmo_stellar,check_qumond_cosmo_stellar,check_qumond_cosmo_step,check_grafic_zoom_reader}.py \
    tests/qumond_cosmo_step.nml.in provenance/results/rar_native_stellar_1279381/{effective.nml,inputs.sha256} |tar -x
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
script=provenance/tools/lcdm_g434_birth_domain.py
python=/home/kjhan/miniconda3/bin/python
"$python" -EB "$script" prepare "$base/runs/rar_native_stellar_1279399" > effective_paths.txt
printf 'Synthetic z49 CDM plus gas, four birth metallicity tests, nstepmax=2\nnoutput=1 aout=1.1 tout=1d100 foutput=fbackup=1000000000\nzero dumps and backups, planned bytes=0 free_bytes=%s\n' "$free" > output_policy.txt
sha256sum job.sbatch ramses_final3d revisions.txt output_policy.txt effective_paths.txt */ssp/* */ic*/ic_* */*/effective.nml > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1
for run in low/allow low/block zero/allow missing/allow; do
    sha256sum -c --status inputs.sha256
    folder="$root/${run%/*}"
    export PHASE0_YIELD_TABLE="$folder/ssp/phase0_yields.dat"
    export PHASE0_SNIA_RUNTIME_CONTRACT="$folder/ssp/snia_effective_ssp_runtime.nml"
    status=0
    (cd "$run" && srun --mpi=pmi2 --cpu-bind=cores ../../ramses_final3d effective.nml > run.log 2>&1) || status=$?
    echo "$status" > "$run/srun.status"
done
sha256sum -c --status inputs.sha256
env -u LD_LIBRARY_PATH "$python" -EB "$script" check > report.json
sha256sum inputs.sha256 report.json */*/run.log */*/srun.status > artifacts.sha256
echo BIRTH_DOMAIN_CHECK_COMPLETE > COMPLETE
