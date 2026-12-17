#!/bin/bash
#SBATCH --job-name=rar-q-pressure-z20
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=08:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_pressure_rescue_long_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_pressure_rescue_long_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full pinned revision}
build_id=${2:?verified diagnostic build}
short_id=${3:?matched compiler short gate}
[[ $build_id =~ ^[0-9]+$ && $short_id =~ ^[0-9]+$ ]]
runner=provenance/tools/qumond_pressure_rescue_long.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
parent=$base/runs/g434_qumond_parent_target_1766830
build=$base/builds/qumond_pressure_rescue_$build_id
short=$base/runs/qumond_pressure_rescue_gate_$short_id
failed=$base/runs/g434_qumond_parent_later_1767322
(cd "$parent"; grep -Fxq G434_QUMOND_PARENT_TARGET_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$build"; grep -Fxq QUMOND_PRESSURE_RESCUE_BUILD_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
(cd "$short"; grep -Fxq QUMOND_PRESSURE_RESCUE_SHORT_GATE_MEASURED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
/home/kjhan/miniconda3/bin/python -B - "$short/comparison.json" <<'PY'
import json,sys
x=json.load(open(sys.argv[1]))
for name in ('RAR_QUMOND_EVOLVE_END_V1','RAR_QUMOND_PUBLICATION_V1'):
    if not x[name]['exact_formatted_values']: raise ValueError('Matched compiler short gate did not pass')
PY
grep -Fq 'nonpositive raw evolving gas internal energy' "$failed/rank_6.log"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/runs/qumond_pressure_rescue_long_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$build_id" > build_id.txt
printf '%s\n' "$short_id" > short_id.txt
ln -s "$parent/ic8" ic8
ln -s "$parent/ssp" ssp
ln -s "$build/ramses_final3d" ramses_final3d
mkdir output_00001
for file in COMPLETE data_00001.h5 info_00001.txt; do ln -s "$parent/output_00001/$file" "output_00001/$file"; done
sed -e 's/^ nrestart=0$/ nrestart=1/' -e '/^ outformat=/a\ informat="hdf5"' \
    -e 's/^ nstepmax=600$/ nstepmax=850/' -e 's/^ aout=0.020$/ aout=1.1/' \
    -e "s/^ riemann='hllc'$/ riemann='llf'/" -e 's/^ slope_type=2$/ slope_type=0/' \
    -e 's/^ pressure_fix=.false.$/ pressure_fix=.true.\n beta_fix=0.0d0/' "$parent/effective.nml" > effective.nml
for setting in cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.false. rt=.false. \
    sink_AGN=.false. agn=.false. smbh=.false. dust_mass_enabled=.false. cooling=.true. metal=.true. \
    use_mond=.true. use_fftw=.true. levelmin=8 levelmax=9 'm_refine=-1.' "riemann='llf'" \
    slope_type=0 pressure_fix=.true. beta_fix=0.0d0 nrestart=1 nstepmax=850 \
    noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    abort_on_mg_nonconvergence=.true.; do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
printf '%s\n' 'Diagnostic only: uniform 256^3 QUMOND parent, first-order LLF, cooling and source-enabled empty stellar roster, zero-beta pressure rescue.' \
    'Start from the original z49 checkpoint; nstepmax=850, past the prior failure at step 836. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9, no new snapshots or backups.' \
    'Acceptance requires one or more rescue events, zero invalid cells or stellar activity, maximum corrected-cell fraction <=1e-6 per step and maximum per-step code-energy delta/thermal <=1e-4. These are diagnostic criteria, not calibrated production limits.' \
    "effective_namelist=$root/effective.nml; parent=$parent/output_00001/data_00001.h5; free_bytes=$free; log_budget=2147483648." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt build_id.txt short_id.txt effective.nml output_policy.txt \
    "$parent/artifacts.sha256" "$build/artifacts.sha256" "$short/artifacts.sha256" "$failed/rank_6.log" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for key in ${!RAR_@}; do unset "$key"; done
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1 RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1 RAR_QUMOND_PRESSURE_RESCUE=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null
grep -Fq 'Run completed' rank_0.log
grep -Fq 'Main step=    850 ' rank_0.log
if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' rank_*.log; then exit 1; fi
test "$(find . -maxdepth 1 -type d -name 'output_*' | wc -l)" = 1
test -L output_00001/data_00001.h5
test -z "$(find . -maxdepth 1 -name 'backup_*' -print -quit)"
/home/kjhan/miniconda3/bin/python -B - <<'PY'
from pathlib import Path
import json,math
rows=[]
for line in Path('rank_0.log').read_text().splitlines():
    if 'RAR_QUMOND_PRESSURE_RESCUE_V1' in line:
        v=line.split('RAR_QUMOND_PRESSURE_RESCUE_V1',1)[1].split()
        if len(v)!=8: raise ValueError('Incomplete energy ledger')
        rows.append([float(s.replace('D','E')) for s in v])
if len(rows)!=539: raise ValueError('Unexpected number of energy records')
if any(not all(math.isfinite(x) for x in row) for row in rows): raise ValueError('Non-finite ledger')
if any(row[3]!=0 or row[5]<0 or row[6]<=0 or row[7]<=0 for row in rows): raise ValueError('Invalid pressure rescue ledger')
if rows[-1][4]<=0.04752: raise ValueError('Did not evolve beyond the earlier failure epoch')
events=sum(int(row[2]) for row in rows)
max_fraction=max(row[2]/256**3 for row in rows)
max_energy=max(row[5]/row[6] for row in rows)
summary=dict(steps=len(rows),first_step=int(rows[0][0]),last_step=int(rows[-1][0]),final_aexp=rows[-1][4],corrected_cell_events=events,
             maximum_corrected_cell_fraction=max_fraction,maximum_per_step_code_energy_fraction=max_energy,
             conditions=dict(maximum_cell_fraction=1e-6,maximum_per_step_energy_fraction=1e-4),
             valid_for='Numerical diagnostic only. No stars, sinks or new snapshot; not a converged galaxy or RAR prediction.')
Path('summary.json').write_text(json.dumps(summary,indent=2)+'\n')
if events<1: raise ValueError('No correction event; replacement branch was not exercised')
if max_fraction>1e-6 or max_energy>1e-4: raise ValueError('Diagnostic correction exceeded predeclared bounds')
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json rank_*.log > artifacts.sha256
echo QUMOND_PRESSURE_RESCUE_LONG_DIAGNOSTIC_MEASURED > COMPLETE
