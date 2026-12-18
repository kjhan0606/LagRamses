#!/bin/bash
#SBATCH --job-name=rar-cloud-live
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_live_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_live_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_cloud_live.sbatch")
root=$base/runs/peak_cloud_live_a7548a3a_v1
build=$base/builds/peak_cloud_build_1777028
prior=$base/runs/peak_dual_restart_1776522
cd "$root"
mkdir claimed
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$SLURM_JOB_ID" > jobid.txt
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 2147483648
(cd "$build";grep -Fxq CLOUD_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
git -C "$repo" diff --quiet "$(cat "$build/revision.txt")" "$rev" -- patch amr bin pm hydro poisson
(cd "$prior";grep -Fxq DUAL_BIRTH_RESTART_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
sed 's/^ foutput=4$/ foutput=1000000000/' "$prior/continuous/effective.nml" | cmp - run/effective.nml
echo "$root/run/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dumps or backups. Budget 2 GiB free=$free." > policy.txt
cp "$build/source/bin/ramses_final3d" .
ln -s "$prior"/{ssp,ic3,ic4,ic5} .
sha256sum job.sbatch revision.txt policy.txt run/effective.nml ic*/* ssp/* ramses_final3d "$build/artifacts.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_EVOLVE_DT=0.05
export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1 RAR_QUMOND_FFT_PRECOND=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0625 RAR_NATIVE_SINK_CLOUD_WIDTH=0.0625
cd run
srun --mpi=pmi2 --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log ../ramses_final3d effective.nml > launcher.log 2>&1
grep -Fq 'Run completed' rank_0.log
if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge' rank_*.log;then exit 1;fi
if compgen -G 'output_*' || compgen -G 'backup_*';then exit 1;fi
cd ..
/home/kjhan/miniconda3/bin/python -IsB - <<'PY' > summary.json
from pathlib import Path
import re,json,math
text=Path('run/rank_0.log').read_text()
def rows(label,n):
    a=[[float(x) for x in tail.split(None,n)[:n]] for tail in text.split(label)[1:]]
    assert a and all(len(row)==n and all(map(math.isfinite,row)) for row in a)
    return a
pub=rows('RAR_QUMOND_PUBLICATION_V1',10)
birth=rows('RAR_GLOBAL_INVENTORY_V1after_native_birth',34)
regrid=rows('RAR_QUMOND_REGRID_INVENTORY_V1',21)
assert pub[-1][0]>=8 and birth[-1][25]>0 and birth[-1][-1]>0
res=max(max(map(abs,row[5:7])) for row in pub)
balance=max(abs(row[7]) for row in pub)
drift=max(max(map(abs,row[2:])) for row in regrid)
assert res<=1e-9 and balance<1e-12 and drift<=1e-11
for label in ('PARTICLE','SINK'):
    values=re.findall('RAR_NATIVE_'+label+r'_MODEL_V1\s+\d+\s+(?:baryon\s+)?(\S+)',text)
    assert values and all(float(x)==.0625 for x in values)
print(json.dumps(dict(epoch=pub[-1][0],stars=birth[-1][25],sinks=birth[-1][-1],regrids=len(regrid),
    max_residual=res,max_balance=balance,max_remap_error=drift,leaves=pub[-1][2]),indent=2))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt jobid.txt policy.txt inputs.sha256 run/{effective.nml,rank_*.log,launcher.log} summary.json > artifacts.sha256
echo CLOUD_LIVE_VERIFIED > COMPLETE
