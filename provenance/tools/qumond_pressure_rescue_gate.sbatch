#!/bin/bash
#SBATCH --job-name=rar-q-pressure-gate
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_pressure_rescue_gate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_pressure_rescue_gate_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full pinned revision}
build_id=${2:?verified diagnostic build ID}
control_id=${3:-}
[[ $build_id =~ ^[0-9]+$ ]]
runner=provenance/tools/qumond_pressure_rescue_gate.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
parent=$base/runs/g434_qumond_parent_target_1766830
build=$base/builds/qumond_pressure_rescue_$build_id
(cd "$parent"; grep -Fxq G434_QUMOND_PARENT_TARGET_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$build"; grep -Fxq QUMOND_PRESSURE_RESCUE_BUILD_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
cases=(baseline disabled rescue)
control_binary=$parent/ramses_final3d
if [[ -n $control_id ]]; then
    [[ $control_id =~ ^[0-9]+$ ]]
    control=$base/builds/qumond_pressure_rescue_$control_id
    (cd "$control"; grep -Fxq QUMOND_PRESSURE_PRECISE_BASELINE_BUILD_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
    control_binary=$control/ramses_final3d
    cases=(baseline disabled)
fi
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 1073741824
completed=$(/home/kjhan/miniconda3/bin/python -c 'import json,sys;print(json.load(open(sys.argv[1]))["steps"])' "$parent/summary.json")
[[ $completed =~ ^[1-9][0-9]*$ ]]
maxstep=$((completed+3))
root=$base/runs/qumond_pressure_rescue_gate_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$build_id" > build_id.txt
printf '%s\n' "${control_id:-original-donor}" > control_id.txt
printf '%s\n' "${#cases[@]} sequential three-step QUMOND restart diagnostics, fixed 256^3 mesh. Baseline and modified binaries use pressure_fix=false; the optional third uses zero-beta rescue." \
  'Each has noutput=1, aout=1.1, tout=1e100, foutput=fbackup=1e9, no snapshots or backups. Reserve 1 GiB for logs.' \
  "Available bytes=$free; original parent checkpoint=$parent/output_00001/data_00001.h5; maxstep=$maxstep." > output_policy.txt
cat output_policy.txt
for case in "${cases[@]}"; do
    mkdir -p "$case/output_00001"
    ln -s "$parent/ic8" "$case/ic8"
    ln -s "$parent/ssp" "$case/ssp"
    for file in COMPLETE data_00001.h5 info_00001.txt; do ln -s "$parent/output_00001/$file" "$case/output_00001/$file"; done
    if [[ $case == baseline ]]; then ln -s "$control_binary" "$case/ramses_final3d"; else ln -s "$build/ramses_final3d" "$case/ramses_final3d"; fi
    sed -e 's/^ nrestart=0$/ nrestart=1/' -e '/^ outformat=/a\ informat="hdf5"' \
        -e "s/^ nstepmax=600$/ nstepmax=$maxstep/" -e 's/^ aout=0.020$/ aout=1.1/' \
        -e "s/^ riemann='hllc'$/ riemann='llf'/" -e 's/^ slope_type=2$/ slope_type=0/' \
        "$parent/effective.nml" > "$case/effective.nml"
    if [[ $case == rescue ]]; then sed -i 's/^ pressure_fix=.false.$/ pressure_fix=.true.\n beta_fix=0.0d0/' "$case/effective.nml"; fi
    for setting in cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.false. rt=.false. \
        sink_AGN=.false. agn=.false. smbh=.false. dust_mass_enabled=.false. cooling=.true. metal=.true. \
        use_mond=.true. use_fftw=.true. levelmin=8 levelmax=9 'm_refine=-1.' "riemann='llf'" \
        slope_type=0 nrestart=1 "nstepmax=$maxstep" noutput=1 aout=1.1 tout=1.0d100 \
        foutput=1000000000 fbackup=1000000000 abort_on_mg_nonconvergence=.true.; do
        grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' "$case/effective.nml")
    done
    if [[ $case == rescue ]]; then grep -Fxq ' pressure_fix=.true.' "$case/effective.nml"; grep -Fxq ' beta_fix=0.0d0' "$case/effective.nml"; else grep -Fxq ' pressure_fix=.false.' "$case/effective.nml"; fi
done
sha256sum job.sbatch revision.txt build_id.txt control_id.txt output_policy.txt */effective.nml \
    "$parent/artifacts.sha256" "$build/artifacts.sha256" "$control_binary" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for key in ${!RAR_@}; do unset "$key"; done
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1 RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1
for case in "${cases[@]}"; do
    export PHASE0_YIELD_TABLE="$root/$case/ssp/phase0_yields.dat"
    export PHASE0_SNIA_RUNTIME_CONTRACT="$root/$case/ssp/snia_effective_ssp_runtime.nml"
    if [[ $case == rescue ]]; then export RAR_QUMOND_PRESSURE_RESCUE=1; else unset RAR_QUMOND_PRESSURE_RESCUE || true; fi
    (cd "$case"; srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null)
    grep -Fq 'Run completed' "$case/rank_0.log"
    grep -Fq "Main step=    $maxstep " "$case/rank_0.log"
    if grep -Eiq 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$case"/rank_*.log; then exit 1; fi
    test "$(find "$case" -maxdepth 1 -type d -name 'output_*' | wc -l)" = 1
    test -L "$case/output_00001/data_00001.h5"
    test -z "$(find "$case" -maxdepth 1 -name 'backup_*' -print -quit)"
done
/home/kjhan/miniconda3/bin/python -B - <<'PY'
from pathlib import Path
import json,re
import numpy as np

def records(path,tag,n):
    lines=iter(Path(path).read_text().splitlines());result=[]
    for line in lines:
        if tag not in line: continue
        values=line.split(tag,1)[1].split()
        while len(values)<n:
            s=next(lines,None)
            if s is None or 'RAR_' in s: raise ValueError('truncated '+tag)
            values.extend(s.split())
        if len(values)!=n: raise ValueError('wrong field count for '+tag)
        result.append([float(re.sub(r'^([-+0-9.]+)([-+]\d{3})$',r'\1E\2',x.replace('D','E'))) for x in values])
    out=np.asarray(result,float).reshape(-1,n)
    if not np.isfinite(out).all(): raise ValueError('non-finite '+tag)
    return out

summary={}
for tag,n in [('RAR_QUMOND_EVOLVE_END_V1',5),('RAR_QUMOND_PUBLICATION_V1',10)]:
    base=records('baseline/rank_0.log',tag,n)
    disabled=records('disabled/rank_0.log',tag,n)
    if len(base)==0 or base.shape!=disabled.shape: raise ValueError('missing or inconsistent '+tag)
    exact=bool(np.array_equal(base,disabled))
    summary[tag]=dict(rows=len(base),exact_formatted_values=exact,max_absolute_difference=float(np.max(abs(base-disabled))))
    if not exact: raise ValueError('disabled-build diagnostic records changed: '+tag)
if Path('rescue/rank_0.log').exists():
    rescue=records('rescue/rank_0.log','RAR_QUMOND_PRESSURE_RESCUE_V1',8)
    if len(rescue)!=3 or np.any(rescue[:,3]!=0) or np.any(rescue[:,5]<0) or np.any(rescue[:,6]<=0) or np.any(rescue[:,7]<=0):
        raise ValueError('invalid or incomplete rescue ledger')
    summary['rescue']=dict(steps=len(rescue),events=int(rescue[:,2].sum()),max_fraction=float(np.max(rescue[:,5]/rescue[:,6])))
summary['limitations']='Formatted global records only, not a bitwise comparison of all cell states. A zero-event rescue does not test the replacement branch.'
Path('comparison.json').write_text(json.dumps(summary,indent=2)+'\n')
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 comparison.json */rank_*.log > artifacts.sha256
echo QUMOND_PRESSURE_RESCUE_SHORT_GATE_MEASURED > COMPLETE
