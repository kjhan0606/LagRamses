#!/bin/bash
#SBATCH --job-name=rar-n49-parent
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=06:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_newton_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_newton_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/runs
rev=$1
mode=$2
test "$SLURM_NTASKS" = 16
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_reference_newton.sbatch")
out=$base/peak_reference_newton_$SLURM_JOB_ID
cd "$out"
mkdir claimed
trap 'touch FAILED' ERR
sha256sum -c --strict --status staged.sha256
test "$(df -B1 --output=avail . |tail -1)" -gt 21474836480
src=$base/peak_reference_gate_1781075
cmp "$src/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_reference_gate_1781075/artifacts.sha256")
(cd "$src";grep -Fxq 'REFERENCE_GATE_VERIFIED q' COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
case "$mode" in
    gate) ref=$src ;;
    target)
        ref=$base/peak_reference_epoch_1781089
        echo "92e6dc7c13bac0a6296a00a94f8df998b4310f54fa3f0ee4d3b9302d3023cfc9  $ref/artifacts.sha256" |sha256sum --strict --status -c -
        (cd "$ref";grep -Fxq 'REFERENCE_EPOCH_VERIFIED q' COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        [[ $3 =~ ^[0-9]+$ ]]
        gate=$base/peak_reference_newton_$3
        (cd "$gate";grep -Fxq 'NEWTON_REFERENCE_VERIFIED gate' COMPLETE
         grep -Fxq "$rev" revision.txt;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        cmp "$gate/effective.nml" <(sed 's/^ nstepmax=800$/ nstepmax=2/;s/^ aout=0.020$/ aout=1.1/' effective.nml)
        cp "$gate/artifacts.sha256" startup.sha256 ;;
    *) exit 2 ;;
esac
cmp effective.nml <(sed 's/^ use_mond=.true.$/ use_mond=.false./' "$ref/effective.nml")
grep -Fxq ' use_mond=.false.' effective.nml
cp "$0" job.sbatch
echo "$rev" >revision.txt
cp "$src"/{ramses_final3d,executable_revisions.txt} .
ln -s "$src"/{ssp,ic8} .
git -C "$repo" show "$rev:provenance/results/peak_random_parent_1772856/summary.json" > selection.json
git -C "$repo" show "$rev:provenance/tools/peak_parent_epoch.py" > peak_parent_epoch.py
mkdir -p provenance/tools tests
cp "$src"/provenance/tools/*.py provenance/tools/
cp "$src"/tests/*.py tests/
sha256sum job.sbatch staged.sha256 revision.txt executable_revisions.txt ramses_final3d effective.nml output_policy.txt selection.json peak_parent_epoch.py provenance/tools/*.py tests/*.py ic8/ic_* ssp/* "$ref/artifacts.sha256" >inputs.sha256
cmp <(grep -E '  (ic8/|ssp/|ramses_final3d$)' inputs.sha256) <(grep -E '  (ic8/|ssp/|ramses_final3d$)' "$ref/inputs.sha256")
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1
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
backups=(backup_*/)
outputs=(output_*/)
test "${#backups[@]}" = 0
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
awk '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!="F" || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export PYTHONPATH="$out/tests:$out/provenance/tools"
py=/home/kjhan/miniconda3/bin/python
"$py" -sB provenance/tools/peak_qfixed_check.py "$mode" > transport.json
if [[ $mode == gate ]];then
    test "${#outputs[@]}" = 0
    cp transport.json summary.json
    extra=()
else
    test "${#outputs[@]}" = 1
    test -f output_00001/COMPLETE
    "$py" -sB peak_parent_epoch.py q > summary.json
    extra=(startup.sha256 output_00001/{COMPLETE,info_00001.txt,data_00001.h5})
fi
"$py" -IsB - "$ref" "$mode" <<'PY' > comparison.json
import json, sys, math
q = json.load(open(sys.argv[1]+"/summary.json"))
n = json.load(open("summary.json"))
for field in ("aexp","min_dt","time_start","time_final","steps","leaves","gas_mass_code"):
    assert math.isclose(n[field],q[field],rel_tol=1e-10),field
assert n["stars"]==q["stars"]==n["sinks"]==q["sinks"]==0
if sys.argv[2]=="target":
    assert n["initial"]==q["initial"] and n["sites_xyz"]==q["sites_xyz"]
print(json.dumps(dict(a=n["aexp"],steps=n["steps"],q_force=q["final_rms_force"],
                      n_force=n["final_rms_force"],ratio=q["final_rms_force"]/n["final_rms_force"]),
                 indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt staged.sha256 effective.nml executable_revisions.txt output_policy.txt *.json timing.txt rank_*.log "${extra[@]}" >artifacts.sha256
echo "NEWTON_REFERENCE_VERIFIED $mode" >COMPLETE
