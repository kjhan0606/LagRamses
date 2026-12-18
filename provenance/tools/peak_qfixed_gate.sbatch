#!/bin/bash
#SBATCH --job-name=rar-qfixed-gate
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=00:40:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qfixed_gate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qfixed_gate_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qfixed_gate.sbatch")
seed=$base/initial_conditions/peak_parent_music_1772889
prior=$base/runs/peak_parent_qepoch_minmod_1774530
build=$base/builds/peak_qfixed_1780430
(cd "$seed";grep -Fxq PAIRED_PARENT_FIELDS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$prior";grep -Fxq Q100_EPOCH_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$build";grep -Fxq Q_FIXED_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
mode=${2:-gate}
prefix=qfixed
mond=.true.
flag=T
if [[ ${3:-Q} == N ]];then
    if [[ "$mode" == target ]];then
        pilot=$base/runs/peak_nfixed_gate_1780498
        (cd "$pilot";grep -Fxq N_FIXED_GATE_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
        cmp "$build/ramses_final3d" "$pilot/ramses_final3d"
    fi
    prefix=nfixed
    mond=.false.
    flag=F
    paired=$base/runs/peak_qfixed_gate_1780445
    audit=$base/analysis/peak_qfixed_audit_1780465
    (cd "$audit";grep -Fxq Q_FIXED_LOG_AUDIT_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    (cd "$paired";sha256sum --strict --status -c inputs.sha256)
    cmp "$build/ramses_final3d" "$paired/ramses_final3d"
else
    test "${3:-Q}" = Q
fi
budget=1073741824
if [[ "$mode" == target ]];then
    budget=8589934592
    audit=$base/analysis/peak_qfixed_audit_1780465
    (cd "$audit";grep -Fxq Q_FIXED_LOG_AUDIT_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    cmp "$build/ramses_final3d" "$base/runs/peak_qfixed_gate_1780445/ramses_final3d"
else
    test "$mode" = gate
fi
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt $((2*budget))
out=$base/runs/peak_${prefix}_${mode}_$SLURM_JOB_ID
cd "$out";mkdir claimed
if [[ "$mode" == target ]];then
    cmp <(sed "s/^ use_mond=$mond$/ use_mond=.true./" effective.nml) "$prior/effective.nml"
    if [[ "$flag" == F ]];then
        partner=$base/runs/peak_qfixed_target_1780480
        cmp <(sed 's/^ use_mond=.false.$/ use_mond=.true./' effective.nml) "$partner/effective.nml"
        cmp "$build/ramses_final3d" "$partner/ramses_final3d"
    fi
    cp "$prior/selection.json" .
    git -C "$repo" show "$rev:provenance/tools/peak_parent_epoch.py" > peak_parent_epoch.py
    steps=800
    target=0.020
else
    cmp <(sed "s/^ use_mond=$mond$/ use_mond=.true./" effective.nml) <(sed 's/^ nstepmax=800$/ nstepmax=2/;s/^ aout=0.020$/ aout=1.1/' "$prior/effective.nml")
    steps=2
    target=1.1
fi
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$build/ramses_final3d" .
cp "$build/revision.txt" executable_revisions.txt
ln -s "$prior"/{ic8,ssp} .
git -C "$repo" show "$rev:provenance/tools/peak_qfixed_check.py" > check.py
grep -Fxq ' slope_type=1' effective.nml
for field in cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.false. rt=.false. \
    "radiation_transport='none'" levelmin=8 levelmax=9 ngridtot=8000000 ngridmax_auto=.false. \
    'nsubcycle=2*1' 'm_refine=-1.' 'ic_refmap_fixed=.false.' "nstepmax=$steps" noutput=1 \
    "aout=$target" tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    "use_mond=$mond" use_fftw=.true. abort_on_mg_nonconvergence=.true. \
    "riemann='hllc'" pressure_fix=.false. cooling=.true. metal=.true. sink_AGN=.false. agn=.false. smbh=.false. bondi=.false. \
    create_sinks=.false. dust_mass_enabled=.false.; do
    grep -Fxq "$field" <(sed 's/^[[:space:]]*//' effective.nml)
done
test "$(grep -c '^ initfile(' effective.nml)" = 1
if [[ "$mode" == target ]];then
    sha256sum selection.json > selection.sha256
    echo "Uniform baryon-only use_mond=$mond through z~49. Cooling and stellar sources active. No AGN, RT or dust. $out/effective.nml noutput=1 aout=0.020 tout=1e100 foutput=fbackup=1e9 one 3.4 GiB dump, no backups. Budget=$budget free=$free." > output_policy.txt
else
echo "Two fixed L8 baryon-only steps with use_mond=$mond in 100 Mpc/h. Cooling and stellar channels active, no unresolved AGN, dust or RT. $out/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9 no snapshots or backups. Budget=$budget free=$free." | tee output_policy.txt
fi
git -C "$repo" archive "$rev" provenance/tools/{g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
sha256sum job.sbatch revision.txt executable_revisions.txt ramses_final3d effective.nml output_policy.txt *.py provenance/tools/*.py tests/*.py ic8/ic_* ssp/* "$seed/artifacts.sha256" > inputs.sha256
if [[ "$mode" == target && "$flag" == F ]];then
    cmp <(grep -E '  (ic8|ssp)/' inputs.sha256) <(grep -E '  (ic8|ssp)/' "$partner/inputs.sha256")
fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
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
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
done
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
if [[ "$mode" == target ]];then
    test "$(find . -maxdepth 1 -type d -name 'output_*' -printf '%f\n')" = output_00001
    test -f output_00001/COMPLETE
    sha256sum --strict --status -c selection.sha256
else
    test -z "$(find . -maxdepth 1 -type d -name 'output_*' -print -quit)"
fi
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
awk -v flag="$flag" '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!=flag || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export PYTHONPATH="$out/tests:$out/provenance/tools"
python_bin=/home/kjhan/miniconda3/bin/python
if [[ "$mode" == target ]];then
    "$python_bin" -sB check.py target > transport.json
    "$python_bin" -sB peak_parent_epoch.py q > summary.json
    "$python_bin" -IsB - "$prior/summary.json" <<'CHECK'
import json, math, sys
old, new = [json.load(open(name)) for name in (sys.argv[1], "summary.json")]
assert old["steps"] == new["steps"] == 621
assert old["initial"] == new["initial"] and new["stars"] == new["sinks"] == 0
assert math.isclose(old["aexp"], new["aexp"], rel_tol=1e-11)
CHECK
else
    "$python_bin" -sB check.py > summary.json
fi
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt "$budget"
sha256sum inputs.sha256 job.sbatch check.py revision.txt effective.nml executable_revisions.txt summary.json timing.txt rank_*.log > artifacts.sha256
if [[ "$mode" == target ]];then
    sha256sum transport.json selection.json output_00001/{COMPLETE,info_00001.txt,data_00001.h5} >> artifacts.sha256
    if [[ "$flag" == F ]];then
        echo N_FIXED_TARGET_VERIFIED > COMPLETE
    else
        echo Q_FIXED_TARGET_VERIFIED > COMPLETE
    fi
else
    if [[ "$flag" == F ]];then
        cmp <(grep -E '  (ic8|ssp)/' inputs.sha256) <(grep -E '  (ic8|ssp)/' "$paired/inputs.sha256")
        "$python_bin" -IsB - "$audit/summary.json" > paired.json <<'CHECK'
import json, sys
q,n = [json.load(open(name)) for name in (sys.argv[1], "summary.json")]
for key in ("steps", "time_start", "time_final", "min_dt", "aexp", "leaves"):
    assert q[key] == n[key], key
assert 0 < n["final_rms_force"] != q["final_rms_force"]
print(json.dumps(dict(q_over_n_final_rms=q["final_rms_force"]/n["final_rms_force"],
                      q_over_n_final_energy=q["energy_code"]/n["energy_code"]), indent=2, allow_nan=False))
CHECK
        sha256sum paired.json >> artifacts.sha256
        echo N_FIXED_GATE_VERIFIED > COMPLETE
    else
        echo Q_FIXED_GATE_VERIFIED > COMPLETE
    fi
fi
