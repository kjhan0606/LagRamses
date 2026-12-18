#!/bin/bash
#SBATCH --job-name=rar-retry-gate
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_retry_gate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_retry_gate_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_retry_gate.sbatch")
ref=$base/runs/peak_parent_qstep_1772901
mode=$2
buildid=$3
[[ $buildid =~ ^[0-9]+$ && ( $mode == auto || $mode == exercise || $mode == half || $mode == replay ) ]]
build=$base/builds/peak_retry_$buildid
out=$base/runs/peak_retry_${mode}_b$buildid
(cd "$ref"; grep -Fxq Q100_TWO_STEPS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$build"; grep -Fxq RETRY_RELINK_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
cd "$out"
mkdir claimed
trap 'touch FAILED' ERR
if [[ $mode == replay || $mode == half ]];then
    for branch in auto exercise;do
        gate=$base/runs/peak_retry_${branch}_b$buildid
        (cd "$gate";grep -Fxq RETRY_VERIFIED COMPLETE;sha256sum -c --strict --status artifacts.sha256 inputs.sha256)
        cmp "$build/ramses_final3d" "$gate/ramses_final3d"
    done
    if [[ $mode == half ]];then
        original=$base/runs/peak_parent_qepoch_1773594
        (cd "$original"; sha256sum --strict --status -c inputs.sha256)
        cmp effective.nml <(sed 's/^ nstepmax=800$/ nstepmax=621/;s/^ aout=0.020$/ aout=1.1/' "$original/effective.nml")
        echo '7551adc8add33c2dd5b08ee0f97432bd5e04345e1b158c51b5bb95ab12bf4993  effective.nml' |sha256sum -c -
        grep -q 'godunov+sync lev= 8 eint_min= -2.122E-14' "$original/rank_12.log"
        for f in "$ref"/ic8/ic_* "$ref"/ssp/*; do cmp "$f" "$original/${f#$ref/}";done
        ln -s "$original/rank_0.log" previous.log
    else
    cmp effective.nml <(sed 's/^ nstepmax=2$/ nstepmax=311/' "$ref/effective.nml")
    cmp effective.nml "$base/runs/peak_parent_flux_replay_b1774224/effective.nml"
    fi
else
cmp effective.nml "$ref/effective.nml"
echo '08a9ba50d0e8ab1eb1ea58ec259db6682cd7d21acce4628161a49cdb10ef7655  effective.nml' | sha256sum -c -
fi
budget=1073741824
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt "$budget"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$SLURM_JOB_ID" > jobid.txt
cp "$build/ramses_final3d" .
cp "$ref"/{executable_revisions.txt,lcdm_g434_metal_layout.py} .
cp -r "$ref"/{tests,provenance} .
ln -s "$ref"/{ic8,ssp} .
script=provenance/tools/g434_qumond_parent_target
git -C "$repo" show "$rev:provenance/tools/peak_retry_check.py" > check.py
git -C "$repo" show "$rev:$script.py" > audit.py
echo "$mode" > mode.txt
echo "$out/effective.nml Uniform HLLC retry test $mode. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9 zero dumps and backups, budget=$budget free=$free" > output_policy.txt
sha256sum job.sbatch revision.txt jobid.txt mode.txt ramses_final3d effective.nml output_policy.txt *.py provenance/tools/*.py tests/*.py ic8/ic_* ssp/* "$ref/summary.json" "$build/artifacts.sha256" > inputs.sha256
if [[ $mode == half ]];then sha256sum previous.log >> inputs.sha256;fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1 RAR_UNIFORM_RETRY=$mode
if [[ $mode == replay || $mode == half ]];then export RAR_UNIFORM_RETRY=auto;fi
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_EVOLVE_DT=0.085 RAR_COOLING_FRW_INTEGRAL=1
if [[ $mode == half ]];then export RAR_QUMOND_EVOLVE_DT=0.0425;fi
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
done
! compgen -G "backup_*" >/dev/null || exit 1
! compgen -G "output_[0-9]*" >/dev/null || exit 1
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
kind=gate
if [[ $mode == replay || $mode == half ]];then kind=target;fi
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB -c 'import json,sys;from pathlib import Path;from audit import audit;print(json.dumps(audit(Path("rank_0.log"),sys.argv[1]),indent=2))' "$kind" > summary.json
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB check.py "$mode" "$ref/summary.json" > checks.json
sha256sum --strict --status -c inputs.sha256
grep '^RAR_TRANSPORT_RETRY_V1' rank_0.log > transport.txt
sha256sum rank_*.log > ranks.sha256
sha256sum inputs.sha256 job.sbatch revision.txt jobid.txt effective.nml executable_revisions.txt summary.json checks.json timing.txt transport.txt ranks.sha256 output_policy.txt mode.txt > artifacts.sha256
echo RETRY_VERIFIED > COMPLETE
