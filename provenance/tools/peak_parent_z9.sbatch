#!/bin/bash
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --job-name=rar-parent-q9
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=18:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_z9_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_z9_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
branch=$2
script=$(realpath "$0")
cmp "$script" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_z9.sbatch")
case "$branch" in
    q) gate=peak_reference_gate_1781075;test "$SLURM_NTASKS" = 16;size=3.4;target=0.1;;
    l) gate=peak_reference_gate_1781076;test "$SLURM_NTASKS" = 8;size=5.2;target=0.10003091600664463;;
    *) exit 2;;
esac
src=$base/runs/$gate
cmp "$src/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/$gate/artifacts.sha256")
(cd "$src";grep -Fxq "REFERENCE_GATE_VERIFIED $branch" COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/runs/peak_parent_z9_$SLURM_JOB_ID
cd "$out"
grep -Fxq "$SLURM_JOB_ID $rev $branch" AUDITED
mkdir claimed
trap 'touch FAILED' ERR
sha256sum -c --strict --status staged.sha256
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 21474836480
cp "$script" job.sbatch
echo "$rev" > revision.txt
cp "$src"/{ramses_final3d,executable_revisions.txt} .
ln -s "$src"/{ssp,ic8} .
if [[ $branch == q ]];then
    cmp effective.nml <(sed 's/^ nstepmax=2$/ nstepmax=1500/;s/^ aout=1.1$/ aout=0.1/' "$src/effective.nml")
else
    cmp effective.nml <(sed 's/^ nstepmax=2$/ nstepmax=512/;s/^ aout=1.1$/ match_aout=.true.\n aout=0.10003091600664463/' "$src/effective.nml")
    qid=$3
    [[ $qid =~ ^[0-9]+$ ]]
    parent=$base/runs/peak_parent_z9_$qid
    if [[ ${4:-} == wide ]];then
        parent=/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_parent9_82MvtRxJ
        (cd "$parent"
         grep -Fxq "$qid" jobid.txt
         grep -Fxq "$rev" revision.txt
         cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/peak_z9_wide.sbatch")
         sha256sum --strict --status -c artifacts.sha256 logs.sha256)
    else
        test "$#" = 3
    fi
    (cd "$parent";grep -Fxq 'PARENT_Z9_VERIFIED q' COMPLETE
     grep -Fxq "$rev" revision.txt;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    /home/kjhan/miniconda3/bin/python -IsB - "$parent" "$target" <<'PY'
import json, math, sys
from pathlib import Path
import h5py
root=Path(sys.argv[1])
with h5py.File(root/"output_00001/data_00001.h5") as f:
    a=f["header"].attrs["aexp"].item()
    assert all(math.isclose(x,float(sys.argv[2]),rel_tol=1.e-10) for x in (a,json.loads((root/"summary.json").read_text())["aexp"]))
PY
    cp "$parent/artifacts.sha256" q_parent.sha256
    grep -Fxq LCDM100_LIMITED_QUARTER_VERIFIED "$base/analysis/peak_quarter_recover_1781200/COMPLETE"
    ln -s "$base/runs/peak_eint_replay_1779954" shadow
    (cd shadow;sha256sum --strict --status -c artifacts.sha256)
fi
echo "$out/effective.nml branch=$branch, z99 to z~9, L8 parent. noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9. One dump about $size GiB, no backup. Budget=10GiB free=$free" > output_policy.txt
git -C "$repo" show "$rev:provenance/results/peak_random_parent_1772856/summary.json" > selection.json
mkdir -p provenance/tools tests
while read -r digest path;do
    case "$path" in
        tests/*.py|provenance/tools/*.py)
            git -C "$repo" show "$rev:$path" > "$path"
            case "$path" in
                provenance/tools/g434_qumond_parent_target.py|provenance/tools/peak_qfixed_check.py|provenance/tools/peak_parent_lstep.py) ;;
                *) echo "$digest  $path" |sha256sum --strict --status -c - ;;
            esac ;;
    esac
done < "$src/inputs.sha256"
git -C "$repo" show "$rev:provenance/results/peak_parent_clock_1790852/summary.json" >clock.json
for f in peak_eint_replay peak_parent_epoch;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
sha256sum job.sbatch revision.txt executable_revisions.txt ramses_final3d effective.nml output_policy.txt clock.json selection.json *.py provenance/tools/*.py tests/*.py ic8/ic_* ssp/* "$src/artifacts.sha256" > inputs.sha256
cmp <(grep -E '  (ic8/|ssp/|ramses_final3d$)' inputs.sha256) <(grep -E '  (ic8/|ssp/|ramses_final3d$)' "$src/inputs.sha256")
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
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
outputs=(output_[0-9]*)
backups=(backup_*)
test "${#outputs[@]}" = 1;test "${outputs[0]}" = output_00001;test "${#backups[@]}" = 0
test -f output_00001/COMPLETE
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export PYTHONPATH="$out/tests:$out/provenance/tools"
py=/home/kjhan/miniconda3/bin/python
if [[ $branch == q ]];then
    grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
    awk '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!="T" || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
    "$py" -sB provenance/tools/peak_qfixed_check.py parent9 > transport.json
else
    count=$(grep -c '^PEAK_WORK ' rank_0.log)
    ((count>=360 && count<=511))
    "$py" -IsB peak_eint_replay.py 1 work_epoch "$count" > probe.json
    grep -Fq '"positive_after_kicks": true' probe.json
    "$py" -IsB provenance/tools/peak_limit_check.py "$count" > limit.json
    "$py" -sB provenance/tools/peak_parent_lstep.py "$target" > lcdm_summary.json
fi
"$py" -sB peak_parent_epoch.py "$branch" parent9 > summary.json
"$py" -IsB - <<'PY'
import json, math
s=json.load(open("summary.json"))
clock=json.load(open("clock.json"))[-1]
assert clock["step"]==1448 and clock["threshold"]==.1
assert math.isclose(s["aexp"],clock["aexp"],rel_tol=1e-10)
assert s["leaves"]==256**3 and len(s["sites_xyz"])==54
PY
sha256sum --strict --status -c inputs.sha256
bytes=0
for f in ./* output_00001/* provenance/tools/*.py tests/*.py;do
    if [[ -f $f && ! -L $f ]];then bytes=$((bytes + $(stat -c %s "$f")));fi
done
test "$bytes" -lt 10737418240
sha256sum inputs.sha256 AUDITED staged.sha256 q_parent*.sha256 lcdm*.sbatch job.sbatch revision.txt effective.nml executable_revisions.txt output_policy.txt *.json timing.txt rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > artifacts.sha256
echo "PARENT_Z9_VERIFIED $branch" > COMPLETE
