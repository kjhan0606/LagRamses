#!/bin/bash
#SBATCH --job-name=rar-z9-trace
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=6G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_trace_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_trace_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
out=$3
dt=0.02125
[[ $rev =~ ^[0-9a-f]{40}$ && $mode =~ ^(gate|replay)$ && $SLURM_NTASKS == 16 ]]
[[ $out =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_trace_${mode}_[a-zA-Z0-9]{8}$ ]]
test "$(realpath "$out")" = "$out"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_trace.sbatch)
build=$base/builds/peak_z9_operands_1893705
old=$base/runs/peak_z9_wide_gate_half_K1I4JPI5
failed=$base/runs/peak_z9_wide_parent9_half_crUBsdBa
cd "$out"
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$SLURM_JOB_ID" >jobid.txt
sha256sum --strict --status -c staged.sha256
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 2147483648
(cd "$build"
 grep -Fxq Z9_OPERANDS_BUILT COMPLETE
 cmp artifacts.sha256 <(show results/peak_z9_operands_1893705/artifacts.sha256)
 sha256sum --strict --status -c artifacts.sha256 products.sha256)
(cd "$old"
 grep -Fxq Z9_HALF_GATE_VERIFIED COMPLETE
 cmp artifacts.sha256 <(show results/peak_z9_gate_1797687/artifacts.sha256)
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
test "$failed/ic8" -ef "$old/ic8"
cmp "$failed/ramses_final3d" "$old/ramses_final3d"
cmp "$failed/audit.py" <(show tools/peak_z9_audit.py)
if [[ $mode == gate ]];then
    reference=$old
    audit=gate_half
    steps=2
    cmp "$old/effective.nml" effective.nml
else
    gate=${4:?gate required}
    [[ $gate =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_trace_gate_[a-zA-Z0-9]{8}$ ]]
    (cd "$gate"
     grep -Fxq Z9_OPERANDS_GATE_VERIFIED COMPLETE
     grep -Fxq "$rev" revision.txt
     sha256sum --strict --status -c artifacts.sha256 logs.sha256 inputs.sha256)
    cmp "$build/ramses_final3d" "$gate/ramses_final3d"
    reference=$failed
    audit=parent9_half
    steps=2896
    (cd "$failed"
     test -f FAILED
     test ! -e COMPLETE
     grep -Fxq 1797701 jobid.txt
     sha256sum --strict --status -c inputs.sha256
     show results/peak_z9_diagnose_1893459/inputs.sha256 | sed -n 's@  failed/rank_@  rank_@p' |sha256sum --strict --status -c -)
    sed 's/^ nstepmax=3000$/ nstepmax=2896/;s/^ aout=0.1$/ aout=1.1/' "$failed/effective.nml" |cmp - effective.nml
    sed 's/^ nstepmax=2$/ nstepmax=2896/' "$gate/effective.nml" |cmp - effective.nml
fi
echo "$out/effective.nml $steps steps. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero snapshots and backups. 2 GiB budget. $free bytes free." |tee policy.txt
cp "$build/ramses_final3d" .
ln -s "$old"/{ssp,ic8,tests,provenance} .
show tools/peak_z9_trace.py >trace.py
show tools/peak_z9_audit.py >audit.py
show tools/g434_qumond_parent_target.py >g434_qumond_parent_target.py
sha256sum *.py *.txt *.sbatch staged.sha256 effective.nml ramses_final3d ic8/ic_* ssp/* "$build/products.sha256" "$reference/inputs.sha256" >inputs.sha256
cmp <(grep -E '  (ic8/|ssp/)' inputs.sha256) <(grep -E '  (ic8/|ssp/)' "$reference/inputs.sha256")
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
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
test "${#files[@]}" -eq 0
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
awk '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!="T" || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export PYTHONPATH="$out:$out/tests:$out/provenance/tools"
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB trace.py "$reference" "$steps"
rc=0
"$py" -sB audit.py "$audit" wide >transport.json 2>audit.err || rc=$?
echo "$rc" >audit.status
test -s precision.json
if [[ $mode == gate ]];then
    test "$rc" == 0
    "$py" -IsB - "$old" <<'PY'
from pathlib import Path
import sys,json
import numpy as np
old,new=[json.loads((root/"transport.json").read_text()) for root in (Path(sys.argv[1]),Path.cwd())]
for name in ("steps","leaves","aexp","final_rms_force","gas_mass_code","energy_code"):
    np.testing.assert_allclose(old[name],new[name],rtol=1e-11,atol=0)
for a,b in zip(old["transport"],new["transport"],strict=True):
    assert a["changed"] == b["changed"]
    np.testing.assert_allclose(a["minima"],b["minima"],rtol=1e-10,atol=1e-22)
PY
fi
test "$(du -sb . |cut -f1)" -lt 2147483648
sha256sum --strict --status -c inputs.sha256
sha256sum rank_*.log transport.json audit.err audit.status >logs.sha256
sha256sum logs.sha256 inputs.sha256 jobid.txt revision.txt staged.sha256 job.sbatch policy.txt timing.txt effective.nml precision.json rounding.json >artifacts.sha256
if [[ $mode == gate ]];then
    echo Z9_OPERANDS_GATE_VERIFIED >COMPLETE
else
    echo 'Diagnostic replay only. No snapshot or production acceptance.' >DIAGNOSTIC
    exit "$rc"
fi
