#!/bin/bash
#SBATCH --job-name=rar-cloud-strip
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_strip_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_strip_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_cloud_strip.sbatch")
root=$base/runs/peak_cloud_strip_v2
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
ln -s "$prior"/{ssp,ic3,ic4,ic5} .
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
cmp run/effective.nml control/effective.nml
echo "$root/control/effective.nml identical schedule and zero outputs" >> policy.txt
(cd "$build";sha256sum --strict --status -c objects.sha256)
mpiifx --version > compiler.txt
cmp compiler.txt "$build/compiler.txt"
mkdir bin
cp "$build"/source/bin/*.{mod,o} bin/
git -C "$repo" archive "$rev" patch/lagRamses/{amr_index.h,qumond_composite_runtime.f90,flag_utils.kjhan.f90} | tar xf -
py=/home/kjhan/miniconda3/bin/python
cd bin
"$py" -IsB - "$build" <<'PY' > ../compile.log 2>&1
from pathlib import Path
import sys, subprocess, shlex
log=Path(sys.argv[1],"make.log").read_text().splitlines()
def command(suffix):
    cmd,=[shlex.split(line) for line in log if line.startswith("mpiifx ") and (" -o "+suffix+" ") in line+" "]
    return cmd
def run(cmd):
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
p=Path("../patch/lagRamses/flag_utils.kjhan.f90")
src=p.read_text()
assert src.count("call userflag_fine(ilevel)")==1
p.write_text(src.replace("call userflag_fine(ilevel)","if(nstep_coarse<4)call userflag_fine(ilevel)"))
run(command("flag_utils.kjhan.o"))
p=p.with_name("qumond_composite_runtime.f90")
src=p.read_text()
assert src.count("nflag=nflag+added")==1
for mode in ["run","control"]:
    changes="""write(*,*) 'CLOUD_PARENT_COUNT',nstep_coarse,lev,myid,added
          nflag=nflag+added"""
    body=src.replace("nflag=nflag+added",changes)
    if mode=="control":
        assert body.count("if(marked)then")==1
        body=body.replace("if(marked)then","if(marked.and.nstep_coarse<4)then")
    p.write_text(body)
    run(command("qumond_composite_runtime.o"))
    cmd=command("ramses_final3d")
    cmd[cmd.index("-o")+1]="../"+mode+"/solver"
    run(cmd)
PY
cd ..
sha256sum job.sbatch revision.txt policy.txt */effective.nml ic*/* ssp/* */solver "$build/artifacts.sha256" > inputs.sha256
for mode in run control;do
    cd "$mode"
    result=0
    srun --mpi=pmi2 --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log ./solver effective.nml > launcher.log 2>&1 || result=$?
    echo "$result" > exit.txt
    if compgen -G 'output_*' || compgen -G 'backup_*';then exit 1;fi
    if grep -Eiq 'failed to converge|NaN/Inf detected|FATAL:|did not converge' rank_*.log;then exit 1;fi
    cd ..
done
test "$(cat run/exit.txt)" = 0
grep -Fq 'Run completed' run/rank_0.log
grep -Fq 'cloud overlaps a leaf wider than its fixed width' control/rank_*.log
"$py" -IsB - <<'PY' > summary.json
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
control=Path('control/rank_0.log').read_text()
before=[x for x in pub if x[0]<4]
assert before
for x,y in zip(before,control.split('RAR_QUMOND_PUBLICATION_V1')[1:],strict=False):
    assert x==[float(v) for v in y.split(None,10)[:10]]
assert control.count('RAR_QUMOND_PUBLICATION_V1')>=len(before)
counts={}
for file in Path('run').glob('rank_*.log'):
    for step,level,rank,num in re.findall(r'CLOUD_PARENT_COUNT\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)',file.read_text()):
        counts[step]=counts.get(step,0)+int(num)
mesh=rows('RAR_QUMOND_MPI_REGRID_V1',4)
assert any(x[2]>x[3] and x[0]>=4 for x in mesh)
assert any(int(t)>=4 and n>0 for t,n in counts.items())
print(json.dumps(dict(epoch=pub[-1][0],stars=birth[-1][25],sinks=birth[-1][-1],regrids=mesh,protected=counts,
    max_residual=res,max_balance=balance,max_remap_error=drift,matched=len(before)),indent=2))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch *.txt compile.log inputs.sha256 {run,control}/{effective.nml,rank_*.log,launcher.log,exit.txt} summary.json > artifacts.sha256
echo CLOUD_STRIP_VERIFIED > COMPLETE
