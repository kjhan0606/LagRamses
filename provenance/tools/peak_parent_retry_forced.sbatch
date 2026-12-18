#!/bin/bash
#SBATCH --job-name=rar-retry-copy
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_retry_forced_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_retry_forced_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_retry_forced.sbatch")
ref=$base/runs/peak_parent_qstep_1772901
build=$base/builds/peak_parent_retry_1774791
out=$base/runs/peak_parent_retry_forced_b1774791
(cd "$ref"; grep -Fxq Q100_TWO_STEPS_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$build"; grep -Fxq RETRY_STAGE_RELINK_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
cd "$out"
mkdir claimed
trap 'touch FAILED' ERR
cmp effective.nml "$ref/effective.nml"
echo '08a9ba50d0e8ab1eb1ea58ec259db6682cd7d21acce4628161a49cdb10ef7655  effective.nml' | sha256sum -c -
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
echo "$out/effective.nml Forced retry from copied pre-transport state at step one. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9 zero dumps and backups, budget=$budget free=$free" > output_policy.txt
sha256sum job.sbatch revision.txt jobid.txt ramses_final3d effective.nml output_policy.txt *.py provenance/tools/*.py tests/*.py ic8/ic_* ssp/* "$ref/summary.json" "$build/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1 RAR_QUMOND_TRANSPORT_WORK_SHADOW=1 RAR_UNIFORM_RETRY=test
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_EVOLVE_DT=0.085 RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
done
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
test -z "$(find . -maxdepth 1 -type d -name 'output_*' -print -quit)"
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB "$script.py" gate rank_0.log > summary.json
/home/kjhan/miniconda3/bin/python -sB - <<'PY' > retry.json
from pathlib import Path
import json,math
retries=[]
stages={}
with open("transport.txt","w") as log:
    for i in range(16):
        for line in Path(f"rank_{i}.log").read_text().splitlines():
            if line.startswith("RAR_UNIFORM_RETRY_V1 "):
                assert i==0
                _,step,attempt,force,neg,nvar,low,error=line.split()
                assert int(neg)==0 and int(nvar)>=5 and float(low)>0 and 0<=float(error)<1e-11
                retries.append((int(step),int(attempt),int(force),float(low),float(error)))
                print(line,file=log)
            if line.startswith("RAR_QUMOND_HLLC_V1 "):
                v=line.split()
                key=(int(v[1]),int(v[4]),i)
                assert key not in stages and int(v[2])==8 and int(v[3])==i+1
                assert int(v[5])==256**3//16 and not any(map(int,v[7:12]))
                stages[key]=float(v[13])
                assert math.isfinite(stages[key]) and stages[key]>0
                print(line,file=log)
assert [r[:3] for r in retries]==[(0,1,1),(0,2,1),(1,1,0)]
assert len(stages)==64
for step in (0,1):
    low=min(stages[step,0,i] for i in range(16))
    assert math.isclose(low,retries[step+1][3],rel_tol=1e-10,abs_tol=0)
    for i in range(16):
        assert math.isclose(stages[step,0,i],stages[step,1,i],rel_tol=1e-9,abs_tol=0.)
print(json.dumps(dict(trials=retries,records=len(stages)),indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt "$budget"
sha256sum inputs.sha256 effective.nml executable_revisions.txt summary.json retry.json transport.txt timing.txt job.sbatch jobid.txt revision.txt output_policy.txt > artifacts.sha256
sha256sum rank_*.log > logs.sha256
sha256sum logs.sha256 >> artifacts.sha256
echo COPY_RETRY_TWO_STEPS_VERIFIED > COMPLETE
