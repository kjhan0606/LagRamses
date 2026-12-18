#!/bin/bash
#SBATCH --job-name=rar-ledger-l14
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ledger_run_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ledger_run_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ledger_run.sbatch")
ref=$base/runs/peak_pilot_l14_1775743_l_match_1776256
build=$base/builds/peak_ledger_1780698
marker=LEDGER_BUILD_VERIFIED
if [[ ${3:-} == mg ]];then
    test "$2" = reference
    build=$base/builds/peak_mg_1781313
    marker=MG_PROBE_BUILT
fi
readonly marker
root=$base/runs/peak_ledger_run_$SLURM_JOB_ID
cd "$root";mkdir claimed
(cd "$ref";grep -Fxq L14_MATCHED_STEP_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$build";grep -Fxq "$marker" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cmp effective.nml "$ref/effective.nml"
cp "$ref"/{matched.json,*.py} .
case "${2:-pilot}" in
pilot) ln -s "$ref"/{ic8,ic9,ic10,ic11,ic12,ic13,ic14,ssp} .;;
reference)
    sha256sum -c --strict staged.sha256
    zoom=$base/initial_conditions/peak_reference_zoom_1781057
    cmp "$zoom/products.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_reference_zoom_1781057/products.sha256")
    cmp "$ref/inputs.sha256" <(git -C "$repo" show "$rev:provenance/results/${ref##*/}/inputs.sha256")
    (cd "$zoom";grep -Fxq PAIRED_REFERENCE_L14_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 products.sha256)
    ln -s "$ref/ssp" .
    git -C "$repo" show "$rev:provenance/tools/peak_reference_fields.py" > reference_fields.py
    env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB reference_fields.py l "$ref" "$zoom"
    sha256sum ic*/ic_* "$zoom/products.sha256" > calibrated.sha256;;
*) exit 2;;
esac
if [[ $marker == MG_PROBE_BUILT ]];then
    git -C "$repo" show "$rev:provenance/tools/peak_mg_check.py" > mg_check.py
    cmp calibrated.sha256 "$base/runs/peak_ledger_run_1781289/calibrated.sha256"
    cmp "$build/probe.f90" <(git -C "$repo" show "$rev:provenance/tools/peak_mg_force.f90")
fi
cp "$build/ramses_final3d" .
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_ledger_check.py" > check.py
cp "$base/runs/peak_reflux_run_1780587/interfaces.json" baseline.json
budget=8589934592
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt $((2*budget))
for setting in 'nstepmax=1' 'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' 'nsubcycle=12*1' 'levelmin=8' 'levelmax=15' 'gpu_hydro=.false.' 'abort_on_mg_nonconvergence=.true.';do
    grep -Fxq "  $setting" effective.nml
done
echo "L14 LCDM single-step $marker, $root/effective.nml, noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dumps. budget=$budget free=$free" > output_policy.txt
sha256sum job.sbatch revision.txt effective.nml ramses_final3d matched.json baseline.json output_policy.txt *.py "$build/artifacts.sha256" "$ref/inputs.sha256" > inputs.sha256
py=/home/kjhan/miniconda3/bin/python
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ -f calibrated.sha256 ]];then sha256sum calibrated.sha256 staged.sha256 >> inputs.sha256;fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_COOLING_LEVEL_SUMMARY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
export RAR_BASE_TREE_AUDIT=1 RAR_MERGED_AGN_INVENTORY=1
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml </dev/null > raw.log 2>&1
# Preserve rank-zero records split across lines by moving only complete diagnostic lines.
grep -Ev '^(PEAK_EINT_STAGE |PEAK_WORK |AMR_LEDGER )' raw.log > run.log
grep -E '^(PEAK_EINT_STAGE |PEAK_WORK |AMR_LEDGER )' raw.log >> run.log
cmp <(LC_ALL=C sort run.log) <(LC_ALL=C sort raw.log)
test -z "$(find . -maxdepth 1 \( -name 'output_[0-9]*' -o -name 'backup_[0-9]*' \) -print -quit)"
for log_token in 'IC/namelist omega_b consistent' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'Run completed'; do grep -Fq "$log_token" run.log; done
if grep -Eiq 'Too many iterations in solve_cooling|ERROR in solve_cooling|failed to converge|NaN/Inf detected|MPI_ABORT|ERROR:|FATAL:' run.log; then exit 1; fi
grep -Eq 'Main step=[[:space:]]*1 ' run.log
grep -Fq RAR_SINK_TREE_APPEND_REBUILD_V1 run.log
total=$(env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_l13_gate.py audit)
env -u LD_LIBRARY_PATH "$py" -B g434_sink_tree_summary.py . --ranks 8 --expected-cdm "$total" > tree_summary.json
mkdir base
for f in base_tree_audit_rank*.txt; do ln -s "../$f" "base/${f/base_tree/sink_tree}"; done
env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_base_tree.py merged > base_summary.json
sha256sum sent.* owner.* > ledger.sha256
env -u LD_LIBRARY_PATH "$py" -IsB check.py > ledger.json
sha256sum --strict --status -c inputs.sha256 ledger.sha256
test "$(du -sb .|cut -f1)" -lt "$budget"
sha256sum inputs.sha256 job.sbatch revision.txt effective.nml output_policy.txt raw.log run.log summary.json ledger.json tree_summary.json base_summary.json ledger.sha256 check.py baseline.json > artifacts.sha256
if [[ -f calibrated.sha256 ]];then
    sha256sum --strict --status -c calibrated.sha256
    sha256sum calibrated.sha256 staged.sha256 >> artifacts.sha256
    if [[ $marker == MG_PROBE_BUILT ]];then
        "$py" -IsB mg_check.py > force.json
        sha256sum mg_check.py force.json >> artifacts.sha256
        echo MG_FORCE_MEASURED > COMPLETE
    else
        echo "REFERENCE_LEDGER_VERIFIED l" > COMPLETE
    fi
    exit 0
fi
echo APPLIED_LEDGER_VERIFIED > COMPLETE
