#!/bin/bash
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_epoch_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_epoch_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
branch=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_reference_epoch.sbatch")
case "$branch" in
    q) gate=peak_reference_gate_1781075;test "$SLURM_NTASKS" = 16;size=3.4;target=0.020;;
    l) gate=peak_reference_gate_1781076;test "$SLURM_NTASKS" = 8;size=5.2;target=0.02000715729523397;;
    *) exit 2;;
esac
src=$base/runs/$gate
cmp "$src/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/$gate/artifacts.sha256")
(cd "$src";grep -Fxq "REFERENCE_GATE_VERIFIED $branch" COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/runs/peak_reference_epoch_$SLURM_JOB_ID
cd "$out";mkdir claimed
trap 'touch FAILED' ERR
sha256sum -c --strict --status staged.sha256
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 21474836480
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$src"/{ramses_final3d,executable_revisions.txt} .
ln -s "$src"/{ssp,ic8} .
if [[ $branch == q ]];then
    cmp effective.nml <(sed 's/^ nstepmax=2$/ nstepmax=800/;s/^ aout=1.1$/ aout=0.020/' "$src/effective.nml")
else
    cmp effective.nml <(sed 's/^ nstepmax=2$/ nstepmax=128/;s/^ aout=1.1$/ match_aout=.true.\n aout=0.02000715729523397/' "$src/effective.nml")
    grep -Fxq LCDM100_LIMITED_QUARTER_VERIFIED "$base/analysis/peak_quarter_recover_1781200/COMPLETE"
    ln -s "$base/runs/peak_eint_replay_1779954" shadow
    (cd shadow;sha256sum --strict --status -c artifacts.sha256)
fi
echo "$out/effective.nml branch=$branch, z99 to z~49, L8 parent. noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9. One dump about $size GiB, no backup. Budget=10GiB free=$free" > output_policy.txt
git -C "$repo" show "$rev:provenance/results/peak_random_parent_1772856/summary.json" > selection.json
cp -r "$src"/{provenance,tests} .
for f in peak_eint_replay peak_parent_epoch;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
sha256sum job.sbatch revision.txt executable_revisions.txt ramses_final3d effective.nml output_policy.txt selection.json *.py provenance/tools/*.py tests/*.py ic8/ic_* ssp/* "$src/artifacts.sha256" > inputs.sha256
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
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
test "$(find . -maxdepth 1 -type d -name "output_*" -printf "%f")" = output_00001
test -f output_00001/COMPLETE
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export PYTHONPATH="$out/tests:$out/provenance/tools"
py=/home/kjhan/miniconda3/bin/python
if [[ $branch == q ]];then
    grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
    awk '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!="T" || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
    "$py" -sB provenance/tools/peak_qfixed_check.py target > transport.json
else
    count=$(grep -c '^PEAK_WORK ' rank_0.log)
    ((count>=109 && count<=115))
    "$py" -IsB peak_eint_replay.py 1 work_epoch "$count" > probe.json
    grep -Fq '"positive_after_kicks": true' probe.json
    "$py" -IsB provenance/tools/peak_limit_check.py "$count" > limit.json
    "$py" -sB provenance/tools/peak_parent_lstep.py "$target" > lcdm_summary.json
fi
"$py" -sB peak_parent_epoch.py "$branch" > summary.json
"$py" -IsB - <<'PY'
import json, math
s=json.load(open("summary.json"))
assert math.isclose(s["aexp"],.02000715729523397,rel_tol=1e-10)
assert s["leaves"]==256**3 and len(s["sites_xyz"])==54
PY
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 10737418240
sha256sum inputs.sha256 job.sbatch revision.txt effective.nml executable_revisions.txt output_policy.txt *.json timing.txt rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > artifacts.sha256
echo "REFERENCE_EPOCH_VERIFIED $branch" > COMPLETE
