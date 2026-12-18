#!/bin/bash
#SBATCH --job-name=rar-l14-z49
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
#SBATCH --time=12:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_lepoch_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_lepoch_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_zoom_lepoch.sbatch")
root=$base/runs/peak_zoom_lepoch_$SLURM_JOB_ID
prior=$base/runs/peak_pilot_l14_1775743_l
calibrated=
target=0.02000715729523397
limit=0.025
steps=160
slope=2
marker=LCDM_ZOOM_EPOCH_VERIFIED
case ${2:-late} in
    late) ;;
    segment)
        [[ $3 =~ ^[0-9]+$ ]]
        stage=$base/analysis/peak_zoom_sync_$3
        (cd "$stage";grep -Fxq 'LCDM_TARGET_VERIFIED 160' COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        cmp "$stage/job.sbatch" <(git -C "$repo" show "$rev:provenance/tools/peak_zoom_sync.sbatch")
        cmp "$stage/candidate.nml" "$root/effective.nml"
        partner=$base/runs/peak_dual_segment_1777535
        (cd "$partner";grep -Fxq DUAL_L14_SEGMENT_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 full.sha256)
        target=$(cat "$stage/epoch.txt")
        [[ $target =~ ^0[.]01[0-9]+$ ]]
        limit=0.0025
        slope=1
        marker=LCDM_ZOOM_SEGMENT_VERIFIED
        ;;
    early|reference)
        target=0.01007596192292711
        limit=0.0009
        steps=16
        slope=1
        marker=LCDM_ZOOM_EARLY_VERIFIED
        partner=$base/runs/peak_dual_series_1776625
        expected=DUAL_SERIES_VERIFIED
        if [[ $2 == reference ]];then
            [[ $3 =~ ^[0-9]+$ ]]
            partner=$base/runs/peak_dual_series_$3
            expected=REFERENCE_SERIES_VERIFIED
            calibrated=$base/runs/peak_ledger_run_1781289
            (cd "$calibrated";grep -Fxq 'REFERENCE_LEDGER_VERIFIED l' COMPLETE
             sha256sum --strict --status -c inputs.sha256 artifacts.sha256 calibrated.sha256)
            grep -Fxq "$SLURM_JOB_ID" "$root/AUDITED"
        fi
        (cd "$partner";grep -Fxq "$expected" COMPLETE;sha256sum --strict --status -c artifacts.sha256 full.sha256)
        /home/kjhan/miniconda3/bin/python -IsB - "$partner" "$target" <<'PYTHON'
import json,sys,math,h5py
from pathlib import Path
folder=Path(sys.argv[1])
target=float(sys.argv[2])
report=json.loads((folder/'summary.json').read_text())
assert report['checkpoint_step']==8
with h5py.File(folder/'output_00001/data_00001.h5') as f:
    hdr=f['header'].attrs
    assert hdr['nstep_coarse'].item()==8
    for epoch in (hdr['aexp'].item(),report['aexp'][7]):
        assert math.isclose(epoch,target,rel_tol=1.e-11,abs_tol=0)
PYTHON
        grep -Eq '^[[:space:]]*slope_type=1$' "$partner/effective.nml"
        ;;
    *) exit 2 ;;
esac
cd "$root"
mkdir claimed
test "$SLURM_NTASKS" = 8
test "$rev" = "$(cat revision.txt)"
cp "$0" job.sbatch
budget=$((40*1024**3))
free=$(df -B1 --output=avail . | tail -1)
((free > budget))
(cd "$prior"; grep -Fxq "L14_FIRST_STEP_VERIFIED l" COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cmp "$prior/effective.nml" <(git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743_l/effective.nml")
sed -e "s/^  nstepmax=1$/  nstepmax=$steps\n  aexp_step_limit=$limit/" -e "s/^  slope_type=2$/  slope_type=$slope/" -e "s/^  aout=1.1$/  match_aout=.true.\n  aout=$target/" "$prior/effective.nml" | cmp - effective.nml
grep -Fxq "  aout=$target" effective.nml
cp "$prior/ramses_final3d" .
if [[ ${2:-late} == reference ]];then
    cp "$calibrated"/{calibrated.sha256,matched.json} .
else
    cp "$prior"/{registration.json,matched.json} .
fi
cp "$prior/summary.json" first_step.json
echo "3f5f12d6c106e59f00040a0de168cb1a3ddf026f849f2afdc40a61765942e8a7  ramses_final3d" | sha256sum -c -
git -C "$repo" show "$rev:provenance/results/lcdm_peak_base_tree_1772772/executable_revision.txt" > executable_revision.txt
if [[ ${2:-late} == reference ]];then
    cmp "$base/runs/peak_zoom_lepoch_1776871/effective.nml" effective.nml
    cp "$calibrated/summary.json" first_step.json
fi
for name in ic{8..14} ssp; do ln -s "${calibrated:-$prior}/$name" .; done
if [[ ${2:-late} == reference ]];then sha256sum --strict --status -c calibrated.sha256;fi
for name in peak_zoom_lepoch peak_eint_gate lcdm_g434_metal_pair; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
echo "Compact LCDM L14 zoom $root/effective.nml nstepmax=$steps noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9. One 16-22 GiB dump, no backups, budget=$budget free=$free" > output_policy.txt
sha256sum job.sbatch revision.txt executable_revision.txt ramses_final3d effective.nml output_policy.txt *.json *.py ic*/ic_* ssp/* "$prior/inputs.sha256" > inputs.sha256
if [[ -n ${partner:-} && $marker == LCDM_ZOOM_EARLY_VERIFIED ]];then
    sha256sum "$partner"/{summary.json,full.sha256,effective.nml} >> inputs.sha256
fi
if [[ $marker == LCDM_ZOOM_SEGMENT_VERIFIED ]];then
    sha256sum "$stage"/{inputs.sha256,artifacts.sha256,summary.json} "$partner"/{summary.json,full.sha256} >> inputs.sha256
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
if [[ ${2:-late} == reference ]];then
    echo LCDM_REFERENCE_EARLY_VERIFIED > COMPLETE
else
    echo "$marker" > COMPLETE
fi
