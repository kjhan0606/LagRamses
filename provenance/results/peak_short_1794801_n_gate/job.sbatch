#!/bin/bash
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_short_run_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_short_run_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
branch=$2
mode=$3
[[ $rev =~ ^[0-9a-f]{40}$ && $branch =~ ^[qln]$ && ( $mode == gate || $mode == epoch ) ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_short_run.sbatch)
seed=$base/initial_conditions/peak_short_ic_1794801
cmp "$seed/artifacts.sha256" <(show results/peak_short_ic_1794801/artifacts.sha256)
(cd "$seed";grep -Fxq PAIRED_SHORT_IC_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 filtered.sha256 staged.sha256)
# The Newtonian control uses the very same baryon-only executable and seed.
source_key=$branch
mond=T
if [[ $branch == n ]];then source_key=q;mond=F;fi
src=$seed/$source_key
check_deck(){
    if [[ $branch == n ]];then
        grep -Fxq ' use_mond=.true.' "$1"
        cmp effective.nml <(sed 's/^ use_mond=.true.$/ use_mond=.false./' "$1")
    else
        cmp effective.nml "$1"
    fi
}
if [[ $source_key == q ]];then
    test "$SLURM_NTASKS" = 16
    size=3.4
    target=0.020
else
    test "$SLURM_NTASKS" = 8
    size=5.2
    target=0.02000715729523397
fi
(cd "$src";sha256sum --strict --status -c inputs.sha256)
out=$base/runs/peak_short_1794801_${branch}_$mode
cd "$out"
check_deck "$seed/${source_key}_$mode.nml"
if [[ $mode == gate ]];then
    target=1.1
    size=0
    budget=1073741824
else
    budget=10737418240
    gate=$base/runs/peak_short_1794801_${branch}_gate
    (cd "$gate";grep -Fxq "SHORT_GATE_VERIFIED $branch" COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp "$0" "$gate/job.sbatch"
    check_deck "$src/effective.nml"
fi
free=$(df -B1 --output=avail . |tail -1)
test "$free" -gt "$((2*budget))"
mkdir claimed
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$SLURM_JOB_ID" >jobid.txt
echo "$out/effective.nml model=$branch stage=$mode start=z99 noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9 no backup expected_GiB=$size budget_bytes=$budget free_bytes=$free" >policy.txt
cp "$src"/{ramses_final3d,executable_revisions.txt,selection.json,peak_parent_epoch.py,peak_eint_replay.py} .
ln -s "$src/ssp" .
ln -s "$seed/filtered_$source_key" ic8
ln -s "$src/provenance" "$src/tests" .
if [[ $mode == epoch ]];then ln -s "$gate" shadow;fi
sha256sum job.sbatch revision.txt jobid.txt policy.txt ramses_final3d executable_revisions.txt effective.nml selection.json *.py provenance/tools/*.py tests/*.py ic8/ic_* ssp/* "$seed/artifacts.sha256" "$src/inputs.sha256" >inputs.sha256
cmp <(grep -E '  (ssp/|ramses_final3d$|ic8/ic_pvar_)' inputs.sha256) <(grep -E '  (ssp/|ramses_final3d$|ic8/ic_pvar_)' "$src/inputs.sha256")
if [[ $branch == n ]];then
    paired=$base/runs/peak_short_1794801_q_gate
    cmp "$paired/artifacts.sha256" <(show results/peak_short_1794801_q_gate/artifacts.sha256)
    (cd "$paired";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp <(grep -E '  (ic8/|ssp/|ramses_final3d$)' inputs.sha256) <(grep -E '  (ic8/|ssp/|ramses_final3d$)' "$paired/inputs.sha256")
fi
if [[ $mode == epoch ]];then
    cmp <(grep '  ic8/' inputs.sha256) <(grep '  ic8/' "$gate/inputs.sha256")
fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
if [[ $source_key == q ]];then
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
backups=(backup_*)
outputs=(output_*)
test "${#backups[@]}" = 0
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq 'IC/namelist omega_b consistent:' rank_0.log
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export PYTHONPATH="$out/tests:$out/provenance/tools"
py=/home/kjhan/miniconda3/bin/python
if [[ $source_key == q ]];then
    grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
    awk -v expected="$mond" '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!=expected || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
else
    grep -Fq 'FFT direct solve DONE' rank_0.log
fi
if [[ $mode == gate ]];then
    test "${#outputs[@]}" = 0
    if [[ $source_key == q ]];then
        "$py" -sB provenance/tools/peak_qfixed_check.py >summary.json
    else
        "$py" -sB provenance/tools/peak_parent_lstep.py >summary.json
        "$py" -IsB provenance/tools/peak_limit_check.py 2 --startup >limit.json
    fi
else
    test "${#outputs[@]}" = 1
    test -f output_00001/COMPLETE
    if [[ $source_key == q ]];then
        "$py" -sB provenance/tools/peak_qfixed_check.py target > transport.json
    else
        count=$(grep -c '^PEAK_WORK ' rank_0.log)
        ((count>=109 && count<=115))
        "$py" -IsB peak_eint_replay.py 1 work_epoch "$count" > probe.json
        grep -Fq '"positive_after_kicks": true' probe.json
        "$py" -IsB provenance/tools/peak_limit_check.py "$count" > limit.json
        "$py" -sB provenance/tools/peak_parent_lstep.py "$target" > lcdm_summary.json
    fi
    "$py" -sB peak_parent_epoch.py "$source_key" > summary.json
    "$py" -IsB - <<'PY'
import json, math
s=json.load(open("summary.json"))
assert math.isclose(s["aexp"],.02000715729523397,rel_tol=1e-10)
assert s["leaves"]==256**3 and len(s["sites_xyz"])==54
PY
fi
sha256sum --strict --status -c inputs.sha256
products=(*.json timing.txt rank_*.log)
if [[ $mode == epoch ]];then products+=(output_00001/{COMPLETE,info_00001.txt,data_00001.h5});fi
stat -c '%s %n' "${products[@]}" ramses_final3d >sizes.txt
awk -v budget="$budget" '{s+=$1} END{exit !(s>0 && s<budget)}' sizes.txt
sha256sum "${products[@]}" >products.sha256
sha256sum job.sbatch revision.txt jobid.txt policy.txt effective.nml executable_revisions.txt timing.txt inputs.sha256 products.sha256 summary.json sizes.txt >artifacts.sha256
echo "SHORT_${mode^^}_VERIFIED $branch" >COMPLETE
