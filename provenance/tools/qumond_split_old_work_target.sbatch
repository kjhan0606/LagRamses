#!/bin/bash
#SBATCH --job-name=rar-q-parent-z19-work
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_split_old_work_target_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_split_old_work_target_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
runner=provenance/tools/qumond_split_old_work_target.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
prior=$base/runs/g434_qumond_parent_later_1767929
gate=$base/runs/qumond_split_old_work_1769238
build=$base/builds/qumond_split_old_work_1769237
for item in "$prior:G434_PARENT_LATER_TARGET_VERIFIED" "$gate:QUMOND_SPLIT_OLD_WORK_MEASURED" "$build:QUMOND_SPLIT_OLD_WORK_RELINK_VERIFIED"; do
    dir=${item%:*}; marker=${item##*:}
    (cd "$dir"; grep -Fxq "$marker" COMPLETE; sha256sum --strict --status -c artifacts.sha256)
done
(cd "$prior"; sha256sum --strict --status -c inputs.sha256)
(cd "$gate"; sha256sum --strict --status -c inputs.sha256)
test "$(cat "$gate/prior_path.txt")" = "$prior"
test "$(cat "$gate/build_path.txt")" = "$build"
cmp "$gate/ramses_final3d" "$build/ramses_final3d"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB - "$gate/summary.json" <<'PY'
import json
import sys
with open(sys.argv[1]) as stream:
    gate = json.load(stream)
assert gate["passed"] and gate["first_step"] == 810 and gate["requested_steps"] == 40
assert gate["negative_split_events"] == 0 and gate["invalid_events"] == 0
PY
free=$(df -B1 --output=avail "$base" | tail -1)
budget=10737418240
test "$free" -gt "$budget"
out=$base/runs/qumond_split_old_work_target_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
for name in ic8 ssp; do ln -s "$prior/$name" "$name"; done
ln -s "$build/ramses_final3d" ramses_final3d
mkdir output_00002
for name in COMPLETE data_00002.h5 info_00002.txt; do ln -s "$prior/output_00002/$name" "output_00002/$name"; done
sed -e 's/^ nstepmax=850$/ nstepmax=930/' -e 's/^ aout=1.1$/ aout=0.05/' \
    "$gate/effective.nml" > effective.nml
diff -u <(sed -E '/^[[:space:]]*(nstepmax|aout)=/d' "$gate/effective.nml") \
        <(sed -E '/^[[:space:]]*(nstepmax|aout)=/d' effective.nml)
for setting in cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.false. sink_AGN=.false. agn=.false. \
    smbh=.false. dust_mass_enabled=.false. rt=.false. cooling=.true. metal=.true. use_mond=.true. use_fftw=.true. \
    'm_refine=-1.' levelmin=8 levelmax=9 "riemann='llf'" slope_type=0 pressure_fix=.false. \
    nrestart=2 nstepmax=930 noutput=1 aout=0.05 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    abort_on_mg_nonconvergence=.true.; do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
mask=$base/runs/qumond_g434_sources_1764143/ic8/ic_refmap
printf '%s  %s\n' f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$mask" | sha256sum --strict --status -c -
git -C "$repo" archive "$rev" provenance/tools/{qumond_split_old_work,g434_qumond_parent_later,g434_parent_peak_registration,g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar xf -
printf '%s\n' 'Provisional fixed-grid baryon-only QUMOND parent target, using the verified old-state-work replay.' \
    'LLF slope zero, cooling and enrichment enabled; sinks and AGN disabled on this unresolved parent.' \
    "effective_namelist=$out/effective.nml nrestart=2 nstepmax=930; timestep cap=0.0425." \
    'noutput=1 aout=0.05 (z=19) tout=1e100 foutput=fbackup=1e9; one target snapshot, no backups.' \
    "Estimated snapshot 4-6 GiB, budget_bytes=$budget free_bytes=$free. No validated restart from this diagnostic output." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt provenance/tools/*.py tests/*.py \
    "$prior/artifacts.sha256" "$prior/summary.json" "$gate/artifacts.sha256" "$build/artifacts.sha256" "$mask" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for key in ${!RAR_@}; do unset "$key"; done
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1 RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1 RAR_QUMOND_SPLIT_OLD_WORK=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null > launcher.log 2>&1
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#outputs[@]}" = 2 && test "${outputs[0]}" = output_00002 && test "${outputs[1]}" = output_00003
test -L output_00002/data_00002.h5 && test "${#backups[@]}" = 0
test -f output_00003/COMPLETE && test -s output_00003/data_00003.h5
test "$(stat -c %s output_00003/data_00003.h5)" -lt "$budget"
steps=$(grep -c 'RAR_QUMOND_EVOLVE_END_V1' rank_0.log)
[[ "$steps" =~ ^[1-9][0-9]*$ ]] && test "$steps" -le 120
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/qumond_split_old_work.py . 0 810 "$steps" > split_audit_raw.json
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB \
    provenance/tools/g434_qumond_parent_later.py target rank_0.log "$prior/summary.json" \
    --target 0.05 --timestep 0.0425 --expected-steps 120 \
    --prior-snapshot "$prior/output_00002/data_00002.h5" --snapshot "$out/output_00003/data_00003.h5" \
    --ic "$out/ic8/ic_deltab" --mask "$mask" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 split_audit_raw.json summary.json launcher.log rank_*.log \
    output_00003/{COMPLETE,data_00003.h5,info_00003.txt} > artifacts.sha256
echo QUMOND_SPLIT_OLD_WORK_Z19_PROVISIONAL_VERIFIED > COMPLETE
