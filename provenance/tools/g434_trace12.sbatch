#!/bin/bash
#SBATCH --job-name=rar-trace12
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=08:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_trace12_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_trace12_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=$PWD
base=/gpfs/kjhan/RAR_QUMOND
root=$base/runs/lcdm_g434_trace12_1755487
build=$base/builds/g434_birth_1755487
cmp "$0" <(git show "$1:provenance/tools/g434_trace12.sbatch")
(
 cd "$build"
 grep -Fxq G434_BIRTH_BUILD_COMPLETE COMPLETE
 grep -Fxq source=56bc54a36985661b729756277967e01d8d52e9b9 revisions.txt
 grep -Fxq runner=3154a4f085b52746eda7fdce1ce72225d945c3d7 revisions.txt
 for flag in trace12 adaptive popiii;do grep -Fxq "$flag=1" revisions.txt;done
 sha256sum -c --status PAYLOAD.sha256
 sha256sum -c --status physics_sources.sha256
 grep -aFq RAR_TRACE12_V1 ramses_final3d
)
cd "$root"
mkdir execution
trap 'if [[ ! -f "$root/TRACE_SAVED" ]]; then touch "$root/INCOMPLETE"; fi' EXIT
cp "$build"/{ramses_final3d,trace12.patch,revisions.txt,PAYLOAD.sha256} .
grep '  ramses_final3d$' PAYLOAD.sha256 | sha256sum -c --status
cp "$0" job.sbatch
printf 'runner=%s\njob=%s\n' "$1" "$SLURM_JOB_ID" > revision.txt
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 8589934592
cd zoom
test ! -e run.log
echo '004668fafbd945f64942b107e63ca91b5e9cb56e2648fe25b24db71bddfab386  effective.nml'|sha256sum -c --status
echo '1f5c20e2b12b63a8e786dfc39b476774e948231435401db7dab53a9b5c397c3b  matched.sha256'|sha256sum -c --status
grep -v '  ../ramses_final3d$' matched.sha256 > fields.sha256
sha256sum -c --status fields.sha256
printf 'Short LCDM z99 L8-13 thermal diagnosis, 12 steps. No snapshots or backups, zero dump bytes. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000. free_bytes=%s\n%s/effective.nml\n' "$free" "$PWD" > ../output_policy.txt
sha256sum effective.nml matched.sha256 fields.sha256 ../{ramses_final3d,revisions.txt,trace12.patch,PAYLOAD.sha256,revision.txt,job.sbatch,output_policy.txt} > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
export RAR_IC_DENSITY_DIAGNOSTICS=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1
sha256sum -c --status inputs.sha256
sha256sum -c --status fields.sha256
sha256sum inputs.sha256 run.log trace12_*.txt > raw.sha256
test -z "$(find . -maxdepth 2 \( -name 'output_*' -o -name 'backup_*' -o -name '*.h5' \) -print -quit)"
for marker in "Run completed" "IC/namelist omega_b consistent" "FFTW3 CPU direct Poisson solver enabled" "FFT direct solve DONE";do
 grep -Fq "$marker" run.log
done
test "$(grep -c RAR_TRACE12_V1 run.log)" = 8
test "$(grep -c 'Main step=' run.log)" = 12
echo DIAGNOSTIC_ONLY > ../TRACE_SAVED
if grep -Ei 'failed to converge|ERROR:|FATAL:|\*\*\* DIAG|Too many iterations in solve_cooling|\b(nan|inf(inity)?)\b' run.log > ../rejections.txt;then
 echo REJECTED > ../PHYSICS_FAILED
 exit 1
fi
