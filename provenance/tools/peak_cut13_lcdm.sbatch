#!/bin/bash
#SBATCH --job-name=rar-l13-cdm
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_lcdm_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_lcdm_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_cut13_lcdm.sbatch")
root=$base/runs/peak_cut13_lcdm_$SLURM_JOB_ID
prior=$base/runs/peak_pilot_l14_1775743_l
proj=$base/analysis/peak_cut13_lcdm_inputs_1778185
mode=$2
cd "$root"; mkdir claimed
test "$SLURM_NTASKS" = 8
test "$rev" = "$(cat revision.txt)"
cp "$0" job.sbatch
sha256sum --strict --status -c approved.sha256
(cd "$prior";grep -Fxq "L14_FIRST_STEP_VERIFIED l" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$proj";grep -Fxq CUT13_LCDM_INPUTS_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$proj/matched.json" .
cp "$prior/ramses_final3d" .
echo "3f5f12d6c106e59f00040a0de168cb1a3ddf026f849f2afdc40a61765942e8a7  ramses_final3d" | sha256sum -c -
git -C "$repo" show "$rev:provenance/results/lcdm_peak_base_tree_1772772/executable_revision.txt" > executable_revision.txt
for name in ic{8..13} ssp;do ln -s "$prior/$name" .;done
for name in peak_zoom_lepoch peak_eint_gate lcdm_peak_l13_gate lcdm_peak_base_tree lcdm_g434_metal_layout lcdm_g434_metal_pair g434_sink_tree_summary lcdm_g434_trace_density;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
free=$(df -B1 --output=avail .|tail -1)
target=0.01007596192292711
marker=CUT13_LCDM_EARLY_VERIFIED
case $mode in
    step)
        git -C "$repo" show "$rev:provenance/results/peak_pilot_l13_1775518_l/effective.nml" | sed -e 's/^  slope_type=2$/  slope_type=1/' -e '/^  nstepmax=1$/a\  aexp_step_limit=0.0009' | cmp - effective.nml
        budget=$((8*1024**3))
        policy="step 1 aout=1.1 no outputs"
        ;;
    early)
        gate=$base/runs/peak_cut13_lcdm_$3
        (cd "$gate";grep -Fxq CUT13_LCDM_STEP_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        cmp ramses_final3d "$gate/ramses_final3d"
        sed -e 's/^  nstepmax=1$/  nstepmax=16/' -e "s/^  aout=1.1$/  match_aout=.true.\n  aout=$target/" "$gate/effective.nml" | cmp - effective.nml
        cp "$gate/summary.json" first_step.json
        budget=$((24*1024**3))
        policy="up to 16 steps aout=$target one dump estimated 7-11 GiB"
        ;;
    segment)
        [[ $3 =~ ^[0-9]+$ ]]
        stage=$base/analysis/peak_cut13_sync_$3
        (cd "$stage";grep -Fxq 'CUT13_TARGET_VERIFIED 160' COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        cmp "$stage/job.sbatch" <(git -C "$repo" show "$rev:provenance/tools/peak_cut13_sync.sbatch")
        cmp "$stage/candidate.nml" effective.nml
        gate=$base/runs/peak_cut13_lcdm_1778195
        (cd "$gate";grep -Fxq CUT13_LCDM_STEP_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        cmp ramses_final3d "$gate/ramses_final3d"
        cp "$gate/summary.json" first_step.json
        target=$(cat "$stage/epoch.txt")
        [[ $target =~ ^0[.]01[0-9]+$ ]]
        sed -e 's/^  nstepmax=1$/  nstepmax=160/' -e 's/^  aexp_step_limit=0.0009$/  aexp_step_limit=0.0025/' -e "s/^  aout=1.1$/  match_aout=.true.\n  aout=$target/" "$gate/effective.nml" | cmp - effective.nml
        budget=$((24*1024**3))
        policy="up to 160 steps aout=$target one dump estimated 7-11 GiB"
        marker=CUT13_LCDM_SEGMENT_VERIFIED
        ;;
    *) exit 2;;
esac
((free > budget))
echo "L13 compact LCDM zoom z99 $root/effective.nml $policy noutput=1 tout=1e100 foutput=fbackup=1e9 no backups budget=$budget free=$free" > output_policy.txt
sha256sum job.sbatch revision.txt executable_revision.txt ramses_final3d effective.nml output_policy.txt *.json *.py ic*/ic_* ssp/* "$prior/inputs.sha256" "$proj/artifacts.sha256" > inputs.sha256
if [[ $mode == segment ]];then
    sha256sum "$stage"/{inputs.sha256,artifacts.sha256,summary.json} "$gate/artifacts.sha256" >> inputs.sha256
fi
py=/home/kjhan/miniconda3/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE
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
if [[ $mode == step ]];then
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml </dev/null > run.log 2>&1
if grep -Fq 'godunov+sync lev=' run.log; then
    printf '%s\n' 'Negative pre-cooling internal energy in first zoom step' >&2
    exit 1
fi
test -z "$(find . -maxdepth 1 \( -name 'output_[0-9]*' -o -name 'backup_[0-9]*' \) -print -quit)"
for marker in 'IC/namelist omega_b consistent' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'Run completed'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'failed to converge|NaN/Inf detected|MPI_ABORT|ERROR:|FATAL:' run.log; then exit 1; fi
grep -Eq 'Main step=[[:space:]]*1 ' run.log
grep -Fq RAR_SINK_TREE_APPEND_REBUILD_V1 run.log
total=$(env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_l13_gate.py audit)
env -u LD_LIBRARY_PATH "$py" -B g434_sink_tree_summary.py . --ranks 8 --expected-cdm "$total" > tree_summary.json
mkdir base
for f in base_tree_audit_rank*.txt; do ln -s "../$f" "base/${f/base_tree/sink_tree}"; done
env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_base_tree.py merged > base_summary.json
    env -u LD_LIBRARY_PATH "$py" -IsB - "$proj/summary.json" <<'PYTHON'
import json,sys
x=json.load(open('summary.json'))
y=json.load(open(sys.argv[1]))
assert x["particles_by_initial_level"]==y["cdm_by_level"] and x["total_cdm"]==y["total"]
PYTHON
    sha256sum --strict --status -c inputs.sha256
    # Count only the bounded set of regular files in this run directory.
    # Input directories are symlinks and are already accounted separately.
    bytes=0
    for f in ./*; do
        if [[ -f $f && ! -L $f ]]; then bytes=$((bytes + $(stat -c %s "$f"))); fi
    done
    test "$bytes" -lt "$budget"
    sha256sum inputs.sha256 summary.json effective.nml job.sbatch revision.txt output_policy.txt tree_summary.json base_summary.json run.log > artifacts.sha256
    echo CUT13_LCDM_STEP_VERIFIED > COMPLETE
    exit 0
fi
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
done
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
test "$(find . -maxdepth 1 -type d -name 'output_*' -printf '%f\n')" = output_00001
test -f output_00001/COMPLETE
test -s output_00001/data_00001.h5
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
env -u LD_LIBRARY_PATH "$py" -sB peak_zoom_lepoch.py "$target" > summary.json
sha256sum --strict --status -c inputs.sha256
# Count direct run and output files without walking the shared filesystem.
bytes=0
for f in ./* output_00001/*; do
    if [[ -f $f && ! -L $f ]]; then bytes=$((bytes + $(stat -c %s "$f"))); fi
done
test "$bytes" -lt "$budget"
sha256sum inputs.sha256 effective.nml executable_revision.txt summary.json timing.txt rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > artifacts.sha256
echo "$marker" > COMPLETE
