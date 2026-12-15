#!/bin/bash
#SBATCH --job-name=rar-g434-fresh
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_fresh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_fresh_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g434_birth_1755081
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/lcdm_g434_fresh.sbatch")
(
    cd "$build"
    grep -Fxq G434_BIRTH_BUILD_COMPLETE COMPLETE
    grep -Fxq source=12e690621aa144e22c827fd01637c3d201d64549 revisions.txt
    grep -Fxq popiii=1 revisions.txt
    grep -Fxq adaptive=1 revisions.txt
    cmp job.sbatch <(git -C "$repo" show "12e690621aa144e22c827fd01637c3d201d64549:provenance/tools/lcdm_g434_birth_build.sbatch")
    grep -Fxq "001037b81993b36bc6cd8cdbbc40e075b4e6462333f13b8bd9ff50b23e4245c4  source/patch/lagRamses/sink_particle.kjhan.f90" physics_sources.sha256
    sha256sum -c --status PAYLOAD.sha256
    sha256sum -c --status physics_sources.sha256
)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/runs/g434_fresh_from_1755081
mkdir "$root/execution"
cd "$root"
trap 'if [[ ! -f "$root/COMPLETE" ]]; then touch "$root/FAILED"; fi' EXIT
cp "$0" job.sbatch
grep -aFq RAR_SINK_SITE_V1 "$build/ramses_final3d"
cp "$build"/{revisions.txt,ramses_final3d} .
grep '  ramses_final3d$' "$build/PAYLOAD.sha256"|sha256sum -c --status
printf 'pilot=%s\npayload=%s\njob=%s\n' "$1" "$(sha256sum "$build/PAYLOAD.sha256"|cut -d' ' -f1)" "$SLURM_JOB_ID" >> revisions.txt
donor=$base/runs/g434_seed_pair_1752764
(cd "$donor";echo '566c530e7d6dfe86e4ac6fce85e661d70a446dff9db56567df36d613d4e6ceb6  inputs.sha256'|sha256sum -c --status;sha256sum -c --status inputs.sha256)
mkdir ssp ic3 ic4
cp "$donor"/ssp/* ssp/
for l in 3 4; do cp "$donor"/ic$l/ic_* ic$l/;done
git -C "$repo" show "$1:provenance/tools/g434_fresh.py" > prepare.py
git -C "$repo" show "$1:provenance/tools/g434_site_report.py" > report.py
export OPENBLAS_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -EB prepare.py "$donor" > effective_paths.txt
printf 'Synthetic z49 stellar site check, 4 steps, no initial BH\nnoutput=1 aout=1.1 tout=1d100 foutput=fbackup=1000000000\nzero dumps and backups, planned bytes=0 free_bytes=%s\n' "$free" > output_policy.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_POSITION_LEDGER=1
sha256sum job.sbatch ramses_final3d revisions.txt output_policy.txt effective_paths.txt ssp/* ic*/ic_* */effective.nml prepare.py report.py > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1
for run in quiet ledger;do
    sha256sum -c --status inputs.sha256
    export PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
    export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
    export RAR_SINK_SITE_LEDGER=0
    if [[ $run = ledger ]];then export RAR_SINK_SITE_LEDGER=1;fi
    (cd "$run";test ! -e ic_sink; srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1)
    for token in "Run completed" "FFT direct solve DONE" "FFTW3 CPU direct Poisson solver enabled" "IC/namelist omega_b consistent" "RAR_STELLAR_BIRTH_V1";do grep -Fq "$token" "$run/run.log"; done
    if grep -Eiq 'failed to converge|ERROR:|FATAL:|NaN/Inf detected|Too many iterations in solve_cooling|Sink IC loaded: added=[1-9]|\b(nan|infinity)\b' "$run/run.log";then exit 1;fi
    grep -E '^(RAR_STELLAR_|RAR_SINK_ACCRETION|RAR_AGN_COMMIT| Main step=|\[RAR_COOLING_LEVEL\])' "$run/run.log" > "$run/trace"
done
test -z "$(find quiet ledger -maxdepth 2 -type d \( -name 'output_*' -o -name 'backup_*' \))"
sha256sum -c --status inputs.sha256
cmp quiet/trace ledger/trace
if grep -q RAR_SINK_SITE_V1 quiet/run.log;then exit 1;fi
grep RAR_SINK_SITE_V1 ledger/run.log > sites.txt
grep -Fq "New sink =" ledger/run.log
awk '$6==1 {n++; for(i=10;i<=18;i++)if($i!=0)exit 1}END{if(!n)exit 1}' sites.txt
env -u LD_LIBRARY_PATH "$py" -EB report.py < sites.txt > summary.json
sha256sum inputs.sha256 */run.log */trace sites.txt summary.json > artifacts.sha256
echo G434_FRESH_COMPLETE > COMPLETE
