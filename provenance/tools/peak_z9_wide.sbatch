#!/bin/bash
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --job-name=rar-z9-q-replay
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=18:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_wide_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_wide_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
out=$3
precision=${5:-wide}
model=T
audit_mode=$mode
[[ $rev =~ ^[0-9a-f]{40}$ ]]
[[ $precision == wide || ( $precision == wide_traced && $mode =~ ^parent9(_half)?$ ) ]]
case "$mode" in
    gate|parent9) dt=0.0425 ;;
    gate_newton|parent9_newton) model=F; audit_mode=${mode%_newton}; dt=0.0425 ;;
    gate_half|parent9_half) dt=0.02125 ;;
    *) exit 2 ;;
esac
[[ $out =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_${mode}_[a-zA-Z0-9]{8}$ ]]
test "$(realpath "$out")" = "$out"
test "$SLURM_NTASKS" = 16
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_wide.sbatch)
build=$base/builds/peak_z9_kick_1795150
orig=$base/runs/peak_parent_z9_1790857
gate=$base/runs/peak_reference_gate_1781075
cd "$out"
mkdir claimed
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$SLURM_JOB_ID" >jobid.txt
sha256sum --strict --status -c staged.sha256
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 21474836480
(cd "$build"
 grep -Fxq Z9_BINARY128_KICK_BUILT COMPLETE
 cmp artifacts.sha256 <(show results/peak_z9_kick_1795150/artifacts.sha256)
 sha256sum --strict --status -c products.sha256 source.sha256 artifacts.sha256)
(cd "$orig"
 grep -Fxq 5619937c8578cc11f13f83371b2a4cd5aeb7cacb revision.txt
 sha256sum --strict --status -c staged.sha256 inputs.sha256)
(cd "$gate"
 grep -Fxq 'REFERENCE_GATE_VERIFIED q' COMPLETE
 cmp artifacts.sha256 <(show results/peak_reference_gate_1781075/artifacts.sha256)
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
if [[ $model == F ]];then
    # Use exactly the wide arithmetic and initial data of the certified QUMOND parent.
    coarse=$base/runs/peak_z9_wide_parent9_82MvtRxJ
    (cd "$coarse"
     grep -Fxq 'PARENT_Z9_VERIFIED q' COMPLETE
     grep -Fxq 1795165 jobid.txt
     cmp artifacts.sha256 <(show results/peak_z9_wide_1795165/artifacts.sha256)
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
    cmp "$build/ramses_final3d" "$coarse/ramses_final3d"
    test "$orig/ic8" -ef "$coarse/ic8"
    if [[ $mode == gate_newton ]];then
        gate=$base/runs/peak_reference_newton_1790980
        (cd "$gate"
         grep -Fxq 'NEWTON_REFERENCE_VERIFIED gate' COMPLETE
         cmp artifacts.sha256 <(show results/peak_reference_newton_1790980/artifacts.sha256)
         sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        sed 's/^ nstepmax=1500$/ nstepmax=2/;s/^ aout=0.1$/ aout=1.1/;s/^ use_mond=.true.$/ use_mond=.false./' \
            "$coarse/effective.nml" | cmp - effective.nml
    fi
    grep -Fxq ' use_mond=.false.' effective.nml
fi
if [[ $mode == gate* ]];then
    cmp effective.nml "$gate/effective.nml"
    echo "Two updates, noutput=1 aout=1.1 (unreachable), no snapshots or backups, 2 GiB budget." >policy.txt
else
    g=/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_gate_o6vz4oQS
    (cd "$g"
     grep -Fxq Z9_KICK_GATE_VERIFIED COMPLETE
     cmp artifacts.sha256 <(show results/peak_z9_gate_$(cat jobid.txt)/artifacts.sha256)
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
    if [[ $mode == parent9_newton ]];then
        g=${4:?verified Newtonian preflight}
        [[ $g =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_gate_newton_[a-zA-Z0-9]{8}$ ]]
        (cd "$g"
         grep -Fxq Z9_NEWTON_GATE_VERIFIED COMPLETE
         grep -Fxq "$rev" revision.txt
         sha256sum --strict --status -c inputs.sha256 logs.sha256 artifacts.sha256)
        sed 's/^ use_mond=.true.$/ use_mond=.false./' "$coarse/effective.nml" |cmp - effective.nml
        sed 's/^ nstepmax=1500$/ nstepmax=2/;s/^ aout=0.1$/ aout=1.1/' effective.nml |cmp - "$g/effective.nml"
    elif [[ $mode == parent9_half ]];then
        half_gate=${4:?verified half-step gate}
        [[ $half_gate =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_gate_half_[a-zA-Z0-9]{8}$ ]]
        (cd "$half_gate"
         grep -Fxq Z9_HALF_GATE_VERIFIED COMPLETE
         if [[ $precision == wide_traced ]]; then
             cmp artifacts.sha256 <(show results/peak_z9_gate_1797687/artifacts.sha256)
         else
             grep -Fxq "$rev" revision.txt
         fi
         sha256sum --strict --status -c inputs.sha256 logs.sha256 artifacts.sha256)
        g=$half_gate
        sed 's/^ nstepmax=1500$/ nstepmax=3000/' "$orig/effective.nml" |cmp - effective.nml
    else
        cmp effective.nml "$orig/effective.nml"
    fi
    cmp "$build/ramses_final3d" "$g/ramses_final3d"
    cmp "$g/audit.py" <(git -C "$repo" show "$(cat "$g/revision.txt"):provenance/tools/peak_z9_audit.py")
    echo "Uniform baryon parent, use_mond=$model, noutput=1 aout=0.1 (z=9), first crossing, 3.4 GiB, 10 GiB budget. Zero backups." >policy.txt
fi
echo "mode=$mode use_mond=$model dt=$dt" >>policy.txt
echo "$out/effective.nml tout=1e100 foutput=fbackup=1e9, free bytes $free" >>policy.txt
cat policy.txt
executable=$build/ramses_final3d
trace_inputs=()
if [[ $precision == wide_traced ]]; then
    trace_build=$base/builds/peak_z9_operands_1893705
    trace_gate=$base/runs/peak_z9_trace_gate_nj6cUJ3l
    (cd "$trace_build"
     grep -Fxq Z9_OPERANDS_BUILT COMPLETE
     cmp artifacts.sha256 <(show results/peak_z9_operands_1893705/artifacts.sha256)
     grep -Fxq "$(sha256sum "$build/artifacts.sha256")" products.sha256
     sha256sum --strict --status -c artifacts.sha256 products.sha256)
    (cd "$trace_gate"
     grep -Fxq Z9_OPERANDS_GATE_VERIFIED COMPLETE
     grep -Fxq 1893764 jobid.txt
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
    executable=$trace_build/ramses_final3d
    cmp "$executable" "$trace_gate/ramses_final3d"
    test "$orig/ic8" -ef "$trace_gate/ic8"
    show tools/peak_z9_trace.py >peak_z9_trace.py
    trace_inputs=("$trace_build/products.sha256" "$trace_gate/artifacts.sha256")
    echo 'Trace the first kick at the predicted and stored thermal minima.' >>policy.txt
fi
cp "$executable" ramses_final3d
ln -s "$orig"/{ssp,ic8,tests,provenance} .
cp "$orig"/{clock.json,selection.json,peak_parent_epoch.py} .
show tools/peak_z9_audit.py >audit.py
show tools/g434_qumond_parent_target.py >g434_qumond_parent_target.py
if [[ $mode == *_half ]];then
    coarse=$base/runs/peak_z9_wide_parent9_82MvtRxJ
    (cd "$coarse"
     grep -Fxq 'PARENT_Z9_VERIFIED q' COMPLETE
     grep -Fxq 1795165 jobid.txt
     cmp artifacts.sha256 <(show results/peak_z9_wide_1795165/artifacts.sha256)
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
    cmp "$build/ramses_final3d" "$coarse/ramses_final3d"
    test ic8 -ef "$coarse/ic8"
    echo "Half step dt=$dt. Coarse clock.json supplies the comparison epochs." >>policy.txt
fi
sha256sum *.py *.json *.txt *.sbatch staged.sha256 effective.nml ramses_final3d ic8/ic_* ssp/* \
    "$orig/inputs.sha256" "$build/products.sha256" "${trace_inputs[@]}" >inputs.sha256
cmp <(grep -E '  (ic8/|ssp/)' inputs.sha256) <(grep -E '  (ic8/|ssp/)' "$gate/inputs.sha256")
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
# Both use the same composite evolution. Only use_mond changes.
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_EVOLVE_DT="$dt" RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' "$f"; then exit 1; fi
done
shopt -s nullglob
files=(output_* backup_*)
if [[ $mode == gate* ]];then test "${#files[@]}" -eq 0;else test "${files[*]}" = output_00001;fi
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
awk -v model="$model" '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!=model || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export PYTHONPATH="$out:$out/tests:$out/provenance/tools"
py=/home/kjhan/miniconda3/bin/python
"$py" -sB audit.py "$audit_mode" "$precision" >transport.json
if [[ $mode == gate_half ]];then
    "$py" -sB - "$coarse" <<'PY'
from pathlib import Path
import sys
import numpy as np
from check_qumond_cosmo_step import records
def read(path):
    return records(path.read_text(),"RAR_QUMOND_EVOLVE_END_V1",5)
new = read(Path("rank_0.log"))
old = read(Path(sys.argv[1])/"rank_0.log")
assert new.shape==(2,5) and old.shape==(1448,5)
np.testing.assert_allclose(new[0,1],old[0,1],rtol=1e-12)
np.testing.assert_allclose(new[-1,[2,4]],old[0,[2,4]],rtol=1e-10)
PY
    marker=Z9_HALF_GATE_VERIFIED
    sha256sum rank_*.log transport.json >logs.sha256
elif [[ $audit_mode == gate ]];then
    test "${#files[@]}" -eq 0
    "$py" -sB audit.py gate original >baseline.json
    "$py" -IsB - "$gate/summary.json" <<'PY'
import json,sys
import numpy as np
old=json.load(open(sys.argv[1]))
new=json.load(open("baseline.json"))
for k in ("steps","leaves","aexp","final_rms_force","gas_mass_code","energy_code"):
    np.testing.assert_allclose(new[k],old[k],rtol=1e-11,atol=0)
for x,y in zip(new["transport"],old["transport"],strict=True):
    assert x["changed"]==y["changed"]
    np.testing.assert_allclose(x["minima"],y["minima"],rtol=1e-10,atol=1e-22)
PY
    marker=Z9_KICK_GATE_VERIFIED
    if [[ $mode == gate_newton ]];then marker=Z9_NEWTON_GATE_VERIFIED;fi
    sha256sum rank_*.log transport.json baseline.json >logs.sha256
else
    test -f output_00001/COMPLETE
    "$py" -sB peak_parent_epoch.py q "$audit_mode" >summary.json
    "$py" -IsB - <<'PY'
import json,math
s=json.load(open("summary.json"))
clock=json.load(open("clock.json"))[-1]
assert clock["step"]==1448 and clock["threshold"]==.1
assert s["steps"]==clock["step"]*(2 if s["mode"]=="parent9_half" else 1)
assert math.isclose(s["aexp"],clock["aexp"],rel_tol=1e-10)
assert s["leaves"]==256**3 and len(s["sites_xyz"])==54
PY
    marker='PARENT_Z9_VERIFIED q'
    if [[ $mode == parent9_newton ]];then marker=Z9_NEWTON_PARENT_VERIFIED;fi
    if [[ $mode == parent9_half ]];then marker=Z9_HALF_PARENT_VERIFIED;fi
    sha256sum rank_*.log transport.json summary.json output_00001/{COMPLETE,info_00001.txt,data_00001.h5} >logs.sha256
fi
bytes=$(stat -c %s * output_00001/* |awk '{s+=$1}END{print s+0}')
test -n "$bytes"
awk -v x="$bytes" -v mode="$mode" 'BEGIN{exit !(x>0 && x<((mode~/^gate/?2:10)*1073741824))}'
sha256sum --strict --status -c inputs.sha256
sha256sum logs.sha256 inputs.sha256 jobid.txt revision.txt staged.sha256 job.sbatch policy.txt timing.txt effective.nml precision.json >artifacts.sha256
echo "$marker" >COMPLETE
