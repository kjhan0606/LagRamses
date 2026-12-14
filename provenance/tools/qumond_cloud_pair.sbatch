#!/bin/bash
#SBATCH --job-name=rar-cloud-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_cloud_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_cloud_pair_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full source revision}
test "$#" -eq 1
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_cloud_pair.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 4294967296
root=$base/runs/qumond_cloud_pair_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch "$root/FAILED"' ERR
printf '%s\n' 'purpose=noncosmological diagnostic pair in fixed refined region, uniform gas, no feedback or cooling' \
 '4 steps dt=0.0002, levels 4/5 and 5/6, Newtonian and QUMOND, width=0.03125' \
 'noutput=1 aout=1.1 tout=1e100 foutput=1000000000 fbackup=1000000000' \
 'dumps=0 backups=0 dump_bytes=0 build and diagnostics reserve=4 GiB' "free_bytes=$free" > output_policy.txt
printf '%s\n' "$revision" > revision.txt
cp "$0" job.sbatch
git clone --quiet --shared --no-checkout "$repo" source
git -C source checkout --quiet --detach "$revision"
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
module list > modules.txt 2>&1
mpiifx --version > compiler.txt
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
source "$root/source/provenance/tools/rar_uniform_cpu_build.sh"
build_solver
sha256sum "$exe" > executable.sha256
test_script=$root/source/provenance/tools/qumond_cloud_pair.py
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_GRAVITY_KICKS=1
unset RAR_QUMOND_STELLAR_SOURCES RAR_QUMOND_SINK_SOURCES RAR_QUMOND_COMPOSITE_CONTINUUM
unset RAR_QUMOND_EMPTY_PIC RAR_QUMOND_STELLAR_PIC RAR_NATIVE_PARTICLE_ROLE RAR_NATIVE_PARTICLE_CLOUD_WIDTH
unset RAR_GLOBAL_INVENTORY RAR_COOLING_COMMIT_LEDGER RAR_QUMOND_COMPOSITE_REGRID
unset RAR_QUMOND_COMPOSITE_OPERATOR RAR_QUMOND_COMPOSITE_SOLVER
export RAR_QUMOND_EVOLVE_DT=0.0002 RAR_NATIVE_PARTICLE_ROLE=diagnostic RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125
env -u LD_LIBRARY_PATH "$python" -B "$test_script" "$root" --prepare
sha256sum L*_*/{effective.nml,ic/ic_part} > inputs.sha256
for name in L{4,5}_{newtonian,qumond}; do
    echo "$root/$name/effective.nml" >> effective_namelist_paths.txt
    (cd "$name" && srun --mpi=pmi2 --ntasks=1 "$exe" effective.nml >run.log 2>&1)
    grep -Fq 'Run completed' "$name/run.log"
    if grep -Eiq 'failed to converge|FATAL:|ERROR:|composite .*failed' "$name/run.log"; then exit 1; fi
    test -z "$(find "$name" -maxdepth 1 -name 'output_*' -o -name 'backup_*')"
done
sha256sum --status -c inputs.sha256
env -u LD_LIBRARY_PATH "$python" -B "$test_script" "$root"
sha256sum summary.json verify_*.json L*_*/*.tsv L*_*/*.log revision.txt job.sbatch > results.sha256
echo 'CLOUD_PAIR_DIAGNOSTIC_COMPLETE' > COMPLETE
