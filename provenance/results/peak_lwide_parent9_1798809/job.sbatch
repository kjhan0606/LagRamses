#!/bin/bash
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --job-name=rar-lwide-gate
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_lwide_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_lwide_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
out=$3
branch=l
target=0.10003091600664463
[[ $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 8 && $mode =~ ^(gate|parent9)$ ]]
[[ $out =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_lwide_${mode}_[a-zA-Z0-9]{8}$ ]]
script=$(realpath "$0")
cmp "$script" <(git -C "$repo" show "$rev:provenance/tools/peak_lwide.sbatch")
cd "$out"
[[ $(pwd -P) == "$out" ]]
mkdir claimed
trap 'touch FAILED' ERR
sha256sum --strict --status -c staged.sha256
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 21474836480
echo "$rev" >revision.txt
echo "$SLURM_JOB_ID" >jobid.txt
cp "$script" job.sbatch
git -C "$repo" show "$rev:provenance/tools/peak_lwide.py" >peak_lwide.py
src=$base/runs/peak_reference_gate_1781076
old=$base/runs/peak_parent_z9_1795166
build=$base/builds/peak_lwide_build_1798736
q=$base/runs/peak_z9_wide_parent9_82MvtRxJ
cmp "$src/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_reference_gate_1781076/artifacts.sha256")
(cd "$src";grep -Fxq 'REFERENCE_GATE_VERIFIED l' COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$build"
 echo 'e89fde8c1934ba4df03a70ad3e87adc165eb06c24a695e88491cea2d6845bd17  artifacts.sha256'|sha256sum -c -
 grep -Fxq LCDM_WIDE_SUMS_BUILT COMPLETE
 sha256sum --strict --status -c artifacts.sha256 products.sha256)
(cd "$old"
 test -f FAILED
 grep -Fxq '1795166 26dbffe2848686cdc0557f095e95118d4e11593f l' AUDITED
 echo '5082f96a4dedb3d1003a124be39986d76e3d3fcdfd4b774a04910064e78525cd  inputs.sha256'|sha256sum -c -
 sha256sum --strict --status -c inputs.sha256 staged.sha256)
ln -s "$old"/{ic8,ssp} .
mkdir -p tests provenance/tools
cp "$old"/tests/*.py tests/
cp "$old"/provenance/tools/*.py provenance/tools/
cp "$old"/{peak_parent_epoch.py,clock.json,selection.json,executable_revisions.txt,q_parent.sha256} .
cp "$build"/ramses_final3d .
cp "$build"/products.sha256 build.sha256
cmp q_parent.sha256 "$q/artifacts.sha256"
if [[ $mode == gate ]];then
    test "$#" = 3
    cmp effective.nml "$src/effective.nml"
    policy="nstepmax=2 aout=1.1 no dumps"
else
    gate=$4
    [[ $gate =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_lwide_gate_[a-zA-Z0-9]{8}$ && $5 =~ ^[0-9]+$ ]]
    (cd "$gate";grep -Fxq "$5" jobid.txt;grep -Fxq "$rev" revision.txt
     grep -Fxq LCDM_WIDE_GATE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp "$gate/ramses_final3d" ramses_final3d
    cmp "$gate/job.sbatch" job.sbatch
    cp "$gate/artifacts.sha256" gate.sha256
    (cd "$q";grep -Fxq 'PARENT_Z9_VERIFIED q' COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
    cmp effective.nml "$old/effective.nml"
    policy="nstepmax=512 match_aout=T aout=$target one dump about 5.2 GiB"
fi
echo "$out/effective.nml LCDM $mode L8 noutput=1 $policy tout=1e100 foutput=fbackup=1e9 budget=10GiB free=$free" >output_policy.txt
echo "$SLURM_JOB_ID $rev l $mode" >AUDITED
shopt -s nullglob
sha256sum job.sbatch jobid.txt revision.txt executable_revisions.txt ramses_final3d effective.nml output_policy.txt clock.json selection.json *.py provenance/tools/*.py tests/*.py ic8/ic_* ssp/* build.sha256 q_parent.sha256 gate*.sha256 "$src/artifacts.sha256" "$old/inputs.sha256" >inputs.sha256
cmp <(grep -E '  (ic8/|ssp/|provenance/tools/|tests/)' inputs.sha256) <(grep -E '  (ic8/|ssp/|provenance/tools/|tests/)' "$old/inputs.sha256")
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
    export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1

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
outputs=(output_[0-9]*)
backups=(backup_*)
test "${#backups[@]}" = 0
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export PYTHONPATH="$out/tests:$out/provenance/tools"
py=/home/kjhan/miniconda3/bin/python
count=$(grep -c '^PEAK_WORK ' rank_0.log)
"$py" -IsB peak_lwide.py "$count" "$src" >precision.json
if [[ $mode == gate ]];then
    test "${#outputs[@]}" = 0
    test "$count" = 2
    "$py" -IsB provenance/tools/peak_limit_check.py 2 --startup >limit.json
    "$py" -sB provenance/tools/peak_parent_lstep.py >summary.json
    cmp summary.json "$src/summary.json"
    "$py" -IsB - "$src" <<'PY'
import json, math, sys
from pathlib import Path
for a,b in zip(json.load(open('limit.json')),json.loads((Path(sys.argv[1])/'limit.json').read_text()),strict=True):
    assert math.isclose(a['minima'].pop(2),b['minima'].pop(2),rel_tol=1e-12)
    assert a==b
PY
    marker=LCDM_WIDE_GATE_VERIFIED
else
    test "${#outputs[@]}" = 1
    test "${outputs[0]}" = output_00001
    test -f output_00001/COMPLETE
    ((count>=360 && count<=511))
    marker='PARENT_Z9_VERIFIED l'
    "$py" -IsB provenance/tools/peak_limit_check.py "$count" > limit.json
    "$py" -sB provenance/tools/peak_parent_lstep.py "$target" > lcdm_summary.json
"$py" -sB peak_parent_epoch.py "$branch" parent9 > summary.json
"$py" -IsB - <<'PY'
import json, math
s=json.load(open("summary.json"))
clock=json.load(open("clock.json"))[-1]
assert clock["step"]==1448 and clock["threshold"]==.1
assert math.isclose(s["aexp"],clock["aexp"],rel_tol=1e-10)
assert s["leaves"]==256**3 and len(s["sites_xyz"])==54
PY
fi
sha256sum --strict --status -c inputs.sha256
bytes=0
for f in ./* output_00001/* provenance/tools/*.py tests/*.py;do
    if [[ -f $f && ! -L $f ]];then bytes=$((bytes + $(stat -c %s "$f")));fi
done
test "$bytes" -lt 10737418240
sha256sum rank_*.log > logs.sha256
sha256sum inputs.sha256 AUDITED staged.sha256 q_parent.sha256 job.sbatch jobid.txt revision.txt effective.nml executable_revisions.txt output_policy.txt *.json timing.txt logs.sha256 output_00001/* > artifacts.sha256
echo "$marker" > COMPLETE
