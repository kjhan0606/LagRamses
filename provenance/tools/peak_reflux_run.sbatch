#!/bin/bash
#SBATCH --job-name=rar-reflux-l14
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_reflux_run_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_reflux_run_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_reflux_run.sbatch")
ref=$base/runs/peak_pilot_l14_1775743_l_match_1776256
build=$base/builds/peak_reflux_1780581
root=$base/runs/peak_reflux_run_$SLURM_JOB_ID
cd "$root";mkdir claimed
(cd "$ref";grep -Fxq L14_MATCHED_STEP_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$build";grep -Fxq REFLUX_SHADOW_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cmp effective.nml "$ref/effective.nml"
ln -s "$ref"/{ic8,ic9,ic10,ic11,ic12,ic13,ic14,ssp} .
cp "$ref"/{matched.json,*.py} .
cp "$build/ramses_final3d" .
cp "$0" job.sbatch
echo "$rev" > revision.txt
budget=8589934592
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt $((2*budget))
for setting in 'nstepmax=1' 'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' 'nsubcycle=12*1' 'levelmin=8' 'levelmax=15' 'gpu_hydro=.false.' 'abort_on_mg_nonconvergence=.true.';do
    grep -Fxq "  $setting" effective.nml
done
echo "L14 LCDM single-step interface probe, $root/effective.nml, noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dumps. budget=$budget free=$free" > output_policy.txt
sha256sum job.sbatch revision.txt effective.nml ramses_final3d matched.json output_policy.txt *.py "$build/artifacts.sha256" "$ref/inputs.sha256" > inputs.sha256
py=/home/kjhan/miniconda3/bin/python
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_COOLING_LEVEL_SUMMARY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
export RAR_BASE_TREE_AUDIT=1 RAR_MERGED_AGN_INVENTORY=1
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml </dev/null > run.log 2>&1
test -z "$(find . -maxdepth 1 \( -name 'output_[0-9]*' -o -name 'backup_[0-9]*' \) -print -quit)"
for marker in 'IC/namelist omega_b consistent' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'Run completed'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'failed to converge|NaN/Inf detected|MPI_ABORT|ERROR:|FATAL:' run.log; then exit 1; fi
grep -Eq 'Main step=[[:space:]]*1 ' run.log
grep -Fq RAR_SINK_TREE_APPEND_REBUILD_V1 run.log
total=$(env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_l13_gate.py audit)
env -u LD_LIBRARY_PATH "$py" -B g434_sink_tree_summary.py . --ranks 8 --expected-cdm "$total" > tree_summary.json
mkdir base
for f in base_tree_audit_rank*.txt; do ln -s "../$f" "base/${f/base_tree/sink_tree}"; done
env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_base_tree.py merged > base_summary.json
env -u LD_LIBRARY_PATH "$py" -IsB - "$ref" > interfaces.json <<'PY'
import math, json, re, sys
from pathlib import Path
ref=Path(sys.argv[1])
log=Path("run.log").read_text()
prior=(ref/"run.log").read_text()
def inventory(text):
    return [list(map(float,b.split()[:33])) for b in re.split(r"RAR_GLOBAL_INVENTORY_V1\s*\w+\s+",text)[1:]]
a,b=inventory(log),inventory(prior)
assert len(a)==len(b)==8
for u,v in zip(a,b):
    assert all(math.isclose(x,y,rel_tol=1e-10,abs_tol=1e-20) for x,y in zip(u,v,strict=True))
grids=json.loads(Path("summary.json").read_text())["initial_grids"]
result={}
for line in log.splitlines():
    if not line.startswith("PEAK_REFLUX "):
        continue
    _,cpu,level,count,faces,changed,cfl,theta,dt=line.split()
    row=result.setdefault(level,dict(ranks=[],grids=0,interfaces=0,limited=0,max_cfl=0,min_theta=1))
    assert cpu not in row["ranks"] and 1<=int(cpu)<=8
    assert int(faces)%4==0 and 0<=int(changed)<=int(faces) and 0<=float(cfl)<1
    assert 0<=float(theta)<=1 and float(dt)>0
    row["ranks"].append(cpu)
    row["grids"]+=int(count)
    row["interfaces"]+=int(faces)
    row["limited"]+=int(changed)
    row["max_cfl"]=max(row["max_cfl"],float(cfl))
    row["min_theta"]=min(row["min_theta"],float(theta))
print(json.dumps(result,indent=2,allow_nan=False),flush=True)
assert set(result)==set(grids)-{"8"}
for level,row in result.items():
    assert row["grids"]==grids[level] and row["interfaces"]>0
PY
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt "$budget"
sha256sum inputs.sha256 job.sbatch revision.txt effective.nml output_policy.txt run.log summary.json interfaces.json tree_summary.json base_summary.json > artifacts.sha256
echo REFLUX_SHADOW_VERIFIED > COMPLETE
