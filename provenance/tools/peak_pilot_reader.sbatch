#!/bin/bash
#SBATCH --job-name=rar-l13-reader
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_reader_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_reader_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
model=$2
case "$model" in
    l) donor=lcdm_peak_base_tree_1772772; test "$SLURM_NTASKS" = 8;;
    q|n) donor=qumond_peak_l13_gate_1772596; test "$SLURM_NTASKS" = 16;;
    *) exit 2;;
esac
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_pilot_reader.sbatch")
level=${3:-13}
case $level in
    13) seed_id=1775518; flux_id=1775524;;
    14) seed_id=1775743; flux_id=1775757;;
    *) exit 2;;
esac
seed=$base/initial_conditions/peak_pilot_l${level}_$seed_id
flux=$base/analysis/peak_pilot_l${level}_flux_$flux_id
(cd "$seed";grep -Fxq "PAIRED_L${level}_MEASURED" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 products.sha256)
(cd "$flux";grep -Fxq INITIAL_FLUX_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
test "$(readlink -f "$flux/zoom")" = "$seed"
root=$base/runs/peak_pilot_l${level}_${seed_id}_$model
mode=${4:-reader}
if [[ $mode == match ]];then
    [[ $level == 14 && $model == l ]]
    prior=$root
    root=${root}_match_$SLURM_JOB_ID
    clock=$base/analysis/peak_match_clock_1776236
    (cd "$clock";grep -Fxq MATCH_CLOCK_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    (cd "$prior";grep -Fxq "L14_FIRST_STEP_VERIFIED l" COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp "$clock/cap.txt" <(git -C "$repo" show "$rev:provenance/results/peak_match_clock_1776236/cap.txt")
else
    [[ $mode == reader ]]
fi
cool=${5:-off}
if [[ $cool == tight ]];then
    [[ $level == 14 && ( ( $model == l && $mode == match ) || ( ( $model == q || $model == n ) && $mode == reader ) ) ]]
    anchor=$base/runs/peak_pilot_l14_1775743_$model
    marker="L14_FIRST_STEP_VERIFIED $model"
    if [[ $model == l ]];then
        anchor=$base/runs/peak_pilot_l14_1775743_l_match_1776256
        marker=L14_MATCHED_STEP_VERIFIED
    fi
    (cd "$anchor";grep -Fxq "$marker" COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp "$anchor/effective.nml" <(git -C "$repo" show "$rev:provenance/results/${anchor##*/}/effective.nml")
    root=$base/runs/peak_cooling_${model}_$SLURM_JOB_ID
    mkdir "$root"
    cp "$anchor/effective.nml" "$root/"
else
    [[ $cool == off ]]
fi
cd "$root"
mkdir claimed
trap 'touch FAILED' ERR
free=$(df -B1 --output=avail .|tail -1)
budget=8589934592
test "$free" -gt $((2*budget))
input_model=$model
if [[ $model == n ]];then input_model=q;fi
if [[ $level == 14 ]]; then
    projection=$base/analysis/peak_mesh_budget_1775787
    coverage=$base/analysis/peak_pilot_clearance_1775762
    for d in "$projection" "$coverage";do
        (cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        test "$(readlink -f "$d/zoom")" = "$seed"
    done
    grep -Fxq "MESH_BUDGET_VERIFIED 14" "$projection/COMPLETE"
    grep -Fxq "PILOT_CLEARANCE_MEASURED 14" "$coverage/COMPLETE"
    /home/kjhan/miniconda3/bin/python -sB - "$coverage/summary.json" <<'PYTHON'
import json,sys
d=json.load(open(sys.argv[1]))
row,=d["apertures"]
if d["last"]!=14 or row["radius_parent"]!=2 or row["particles"]!=33*64**3 or any(
        row[k] for k in ("centre_misses","cic_misses","possible_incoming")):
    raise ValueError("Compact L14 region needs a wider mask")
PYTHON
    git -C "$repo" show "$rev:provenance/tools/peak_pilot_l14_deck.py" > peak_pilot_l14_deck.py
    git -C "$repo" show "$rev:provenance/results/$donor/effective.nml" > donor.nml
    /home/kjhan/miniconda3/bin/python -sB peak_pilot_l14_deck.py "$model" donor.nml > expected.nml
    if [[ $mode == match ]];then
        cmp expected.nml "$prior/effective.nml"
        cmp effective.nml <(sed "/^  nstepmax=1$/a\  aexp_step_limit=$(cat "$clock/cap.txt")" expected.nml)
        grep -Fxq "  aexp_step_limit=$(cat "$clock/cap.txt")" effective.nml
    else
        cmp effective.nml expected.nml
    fi
elif [[ $model == n ]]; then
    cmp effective.nml <(git -C "$repo" show "$rev:provenance/results/$donor/effective.nml" |
        sed 's/^ use_mond=.true.$/ use_mond=.false./')
    grep -Fxq ' use_mond=.false.' effective.nml
else
    cmp effective.nml <(git -C "$repo" show "$rev:provenance/results/$donor/effective.nml")
fi
if [[ $cool == tight ]];then
    sed -i 's/^  cooling_varmax=4.0d0$/  cooling_varmax=256.0d0/' effective.nml
    grep -Fxq '  cooling_varmax=256.0d0' effective.nml
    cmp "$anchor/effective.nml" <(sed 's/^  cooling_varmax=256.0d0$/  cooling_varmax=4.0d0/' effective.nml)
    git -C "$repo" show "$rev:provenance/tools/peak_cooling_pair.py" > peak_cooling_pair.py
fi
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$SLURM_JOB_ID" > jobid.txt
cp "$base/runs/$donor/ramses_final3d" .
git -C "$repo" show "$rev:provenance/results/$donor/inputs.sha256" | grep '  ramses_final3d$' | sha256sum --strict -c -
ln -s "$base/runs/$donor/ssp" ssp
for f in peak_pilot_reader lcdm_g434_metal_layout lcdm_g434_metal_pair lcdm_peak_l13_gate lcdm_peak_base_tree lcdm_g434_trace_density g434_sink_tree_summary qumond_g434_sources qumond_zoom_tracer;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
for f in check_qumond_cosmo_step check_grafic_zoom_reader;do
    git -C "$repo" show "$rev:tests/$f.py" > "$f.py"
done
py=/home/kjhan/miniconda3/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE
"$py" -B peak_pilot_reader.py "$seed" "$input_model" "$level"
for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.true.' 'poisson=.true.' 'use_fftw=.true.' 'nrestart=0' 'nstepmax=1' 'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' 'levelmin=8' 'abort_on_mg_nonconvergence=.true.' 'sink=.true.' 'sink_AGN=.true.' 'agn=.true.' 'cooling=.true.' 'metal=.true.' 'eps_star=0.01' 'rt=.false.' 'dust_mass_enabled=.false.';do
    sed 's/^[[:space:]]*//' effective.nml | grep -Fx "$setting" >/dev/null
done
printf '%s\n' "L$level $model reader plus first hydro step, $root/effective.nml, noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No snapshots or backups. budget=$budget free=$free" > output_policy.txt
sha256sum job.sbatch jobid.txt revision.txt ramses_final3d effective.nml output_policy.txt registration.json *.py ic*/ic_* ssp/* "$seed/artifacts.sha256" "$flux/artifacts.sha256" > inputs.sha256
if [[ $level == 14 ]];then
    sha256sum donor.nml "$projection/artifacts.sha256" "$coverage/artifacts.sha256" >> inputs.sha256
fi
if [[ $mode == match ]];then
    cmp registration.json "$base/runs/peak_pilot_l14_1775743_q/registration.json"
    pattern='  (ramses_final3d|registration.json|ic[0-9]+/ic_.*|ssp/.*)$'
    cmp <(grep -E "$pattern" inputs.sha256) <(grep -E "$pattern" "$prior/inputs.sha256")
    sha256sum "$clock"/{summary.json,cap.txt} "$prior/inputs.sha256" >> inputs.sha256
fi
if [[ $cool == tight ]];then
    pattern='  (ramses_final3d|registration.json|ic[0-9]+/ic_.*|ssp/.*)$'
    cmp <(grep -E "$pattern" inputs.sha256) <(grep -E "$pattern" "$anchor/inputs.sha256")
    sha256sum "$anchor/artifacts.sha256" >> inputs.sha256
fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
if [[ $model == l ]];then
export RAR_COOLING_LEVEL_SUMMARY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
export RAR_BASE_TREE_AUDIT=1 RAR_MERGED_AGN_INVENTORY=1
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml </dev/null > run.log 2>&1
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
    if [[ $mode == match ]];then
        env -u LD_LIBRARY_PATH "$py" -IsB - "$clock/summary.json" <<'PYTHON'
import json, sys, re, math
c=json.load(open(sys.argv[1]))
report=json.load(open("summary.json"))
assert abs(report["final_a"]-c["target"])<1e-13
log=open("run.log").read()
rows=re.findall(r"RAR_FRW_CLOCK\] level=(\d+) end=\s*(\S+) dt=\s*(\S+) seconds=\s*(\S+)",log)
assert sorted(int(row[0]) for row in rows)==list(range(8,15))
for level, end, dt, seconds in rows:
    assert abs(float(end)-c["tau0"]-c["delta_tau"])<1e-10
    assert math.isclose(float(dt),c["delta_tau"],rel_tol=1e-9)
    assert float(seconds)>0 and float(seconds)==float(rows[0][3])
PYTHON
    fi
    products=(run.log tree_summary.json base_summary.json *_tree_audit_rank*.txt matched.json)
else
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.01 RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
# Two finest cells in fractional box units for this no-birth startup test.
width=0.000244140625
if [[ $level == 14 ]];then width=0.0001220703125;fi
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=$width RAR_NATIVE_SINK_CLOUD_WIDTH=$width
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi; done
shopt -s nullglob
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#outputs[@]}" = 0
test "${#backups[@]}" = 0
env -u LD_LIBRARY_PATH "$py" -B qumond_g434_sources.py audit rank_0.log --expected-steps 1 --timestep-cap 0.01 --adaptive --registration registration.json > summary.json
env -u LD_LIBRARY_PATH "$py" -B -c 'import json; p=json.load(open("summary.json")); assert abs(p["gas_mass"]-1.)<1e-5, p["gas_mass"]'
    if [[ $model == n ]]; then
        grep -Eq 'RAR_COMPOSITE_MODEL_V1[[:space:]]+F[[:space:]]+0' rank_0.log
        if grep -Eq 'RAR_COMPOSITE_MODEL_V1[[:space:]]+T' rank_0.log; then exit 1; fi
        env -u LD_LIBRARY_PATH "$py" -B -c 'import json; assert all(y==0 for x,y in json.load(open("summary.json"))["iterations"])'
    fi
    products=(rank_*.log timing.txt)
fi
if [[ $cool == tight ]];then
    env -u LD_LIBRARY_PATH "$py" -IsB peak_cooling_pair.py "$model" "$anchor" > cooling.json
    products+=(cooling.json)
fi
sha256sum --strict --status -c inputs.sha256
test "$(du -sb . | cut -f1)" -lt "$budget"
sha256sum inputs.sha256 summary.json "${products[@]}" > artifacts.sha256
if [[ $cool == tight ]];then
    echo "L14_COOLING_VERIFIED $model" > COMPLETE
elif [[ $mode == match ]];then
    echo L14_MATCHED_STEP_VERIFIED > COMPLETE
else
    echo "L${level}_FIRST_STEP_VERIFIED $model" > COMPLETE
fi
