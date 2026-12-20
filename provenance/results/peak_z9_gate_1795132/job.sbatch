#!/bin/bash
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --job-name=rar-z9-wide-gate
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=00:30:00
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
branch=q
[[ $rev =~ ^[0-9a-f]{40}$ && ( $mode == gate || $mode == parent9 ) ]]
[[ $out =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_${mode}_[a-zA-Z0-9]{8}$ ]]
test "$(realpath "$out")" = "$out"
test "$SLURM_NTASKS" = 16
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_wide.sbatch)
build=$base/builds/peak_z9_build_1795115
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
 grep -Fxq Z9_BINARY128_SUMS_BUILT COMPLETE
 cmp artifacts.sha256 <(show results/peak_z9_build_1795115/artifacts.sha256)
 sha256sum --strict --status -c products.sha256 artifacts.sha256)
(cd "$orig"
 grep -Fxq 5619937c8578cc11f13f83371b2a4cd5aeb7cacb revision.txt
 sha256sum --strict --status -c staged.sha256 inputs.sha256)
(cd "$gate"
 grep -Fxq 'REFERENCE_GATE_VERIFIED q' COMPLETE
 cmp artifacts.sha256 <(show results/peak_reference_gate_1781075/artifacts.sha256)
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
if [[ $mode == gate ]];then
    cmp effective.nml "$gate/effective.nml"
    echo "Two updates, noutput=1 aout=1.1 (unreachable), no snapshots or backups, 2 GiB budget." >policy.txt
else
    g=/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_gate_FFFtDOwR
    (cd "$g"
     grep -Fxq Z9_WIDE_GATE_VERIFIED COMPLETE
     cmp artifacts.sha256 <(show results/peak_z9_gate_$(cat jobid.txt)/artifacts.sha256)
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
    cmp effective.nml "$orig/effective.nml"
    cmp "$build/ramses_final3d" "$g/ramses_final3d"
    cmp "$g/audit.py" <(show tools/peak_z9_audit.py)
    echo "Uniform QUMOND parent, noutput=1 aout=0.1 (z=9), first crossing, 3.4 GiB, 10 GiB budget. Zero backups." >policy.txt
fi
echo "$out/effective.nml tout=1e100 foutput=fbackup=1e9, free bytes $free" >>policy.txt
cat policy.txt
cp "$build/ramses_final3d" .
ln -s "$orig"/{ssp,ic8,tests,provenance} .
cp "$orig"/{clock.json,selection.json,peak_parent_epoch.py} .
show tools/peak_z9_audit.py >audit.py
sha256sum *.py *.json *.txt *.sbatch staged.sha256 effective.nml ramses_final3d ic8/ic_* ssp/* "$orig/inputs.sha256" "$build/products.sha256" >inputs.sha256
cmp <(grep -E '  (ic8/|ssp/)' inputs.sha256) <(grep -E '  (ic8/|ssp/)' "$gate/inputs.sha256")
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
if [[ $branch == q ]];then
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
else
    export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1
fi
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
test -z "$(printf '%s' "${files[@]}")" || [[ $mode == parent9 && ${files[*]} == output_00001 ]]
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
awk '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!="T" || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export PYTHONPATH="$out/tests:$out/provenance/tools"
py=/home/kjhan/miniconda3/bin/python
"$py" -sB audit.py "$mode" wide >transport.json
if [[ $mode == gate ]];then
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
    marker=Z9_WIDE_GATE_VERIFIED
    sha256sum rank_*.log transport.json baseline.json >logs.sha256
else
    test -f output_00001/COMPLETE
    "$py" -sB peak_parent_epoch.py q parent9 >summary.json
    "$py" -IsB - <<'PY'
import json,math
s=json.load(open("summary.json"))
clock=json.load(open("clock.json"))[-1]
assert clock["step"]==1448 and clock["threshold"]==.1
assert math.isclose(s["aexp"],clock["aexp"],rel_tol=1e-10)
assert s["leaves"]==256**3 and len(s["sites_xyz"])==54
PY
    marker='PARENT_Z9_VERIFIED q'
    sha256sum rank_*.log transport.json summary.json output_00001/{COMPLETE,info_00001.txt,data_00001.h5} >logs.sha256
fi
bytes=$(stat -c %s * output_00001/* 2>/dev/null |awk '{s+=$1}END{print s+0}' || true)
test -n "$bytes"
awk -v x="$bytes" -v mode="$mode" 'BEGIN{exit !(x>0 && x<((mode=="gate"?2:10)*1073741824))}'
sha256sum --strict --status -c inputs.sha256
sha256sum logs.sha256 inputs.sha256 jobid.txt revision.txt staged.sha256 job.sbatch policy.txt timing.txt effective.nml precision.json >artifacts.sha256
echo "$marker" >COMPLETE
