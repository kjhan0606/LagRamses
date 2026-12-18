#!/bin/bash
#SBATCH --job-name=rar-q-parent-z21-sonic
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_parent_z21_sonic_gate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_parent_z21_sonic_gate_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
mode=${2:-gate}
prior=$base/runs/g434_qumond_parent_later_1767929
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_parent_z21_sonic_gate.sbatch")
(
    cd "$prior"
    grep -Fxq G434_PARENT_LATER_TARGET_VERIFIED COMPLETE
    sha256sum --strict --status -c inputs.sha256 artifacts.sha256
    grep -Fxq 'llf 0' hydro_method.txt
)
case "$mode" in
    gate) steps=40; maxstep=850; target=1.1; budget=2147483648 ;;
    target)
        gate=$base/runs/g434_parent_z21_sonic_gate_1778805
        (cd "$gate"; grep -Fxq G434_PARENT_Z21_SONIC_GATE_VERIFIED COMPLETE
         sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
        steps=120; maxstep=930; target=0.05; budget=10737418240 ;;
    *) exit 2 ;;
esac
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt "$budget"
out=$base/runs/g434_parent_z21_sonic_${mode}_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
for name in ic8 ssp ramses_final3d; do ln -s "$prior/$name" "$name"; done
mkdir output_00002
for name in COMPLETE data_00002.h5 info_00002.txt; do ln -s "$prior/output_00002/$name" "output_00002/$name"; done
sed -e 's/^ nrestart=1$/ nrestart=2/' -e "s/^ nstepmax=1511$/ nstepmax=$maxstep/" \
    -e "s/^ aout=0.045$/ aout=$target/" -e 's/^ slope_type=0$/ slope_type=9/' \
    "$prior/effective.nml" > effective.nml
for setting in cosmo=.true. hydro=.true. poisson=.true. pic=.true. sink=.false. rt=.false. \
    sink_AGN=.false. agn=.false. smbh=.false. dust_mass_enabled=.false. cooling=.true. metal=.true. \
    use_mond=.true. use_fftw=.true. levelmin=8 levelmax=9 'm_refine=-1.' "riemann='llf'" \
    slope_type=9 pressure_fix=.false. nrestart=2 "nstepmax=$maxstep" noutput=1 "aout=$target" tout=1.0d100 \
    foutput=1000000000 fbackup=1000000000 abort_on_mg_nonconvergence=.true.; do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
if [[ "$mode" == target ]]; then
    diff -u <(sed -E '/^[[:space:]]*(nstepmax|aout)=/d' "$gate/effective.nml") \
            <(sed -E '/^[[:space:]]*(nstepmax|aout)=/d' effective.nml)
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB - "$gate/summary.json" <<'PY'
import json
import sys
with open(sys.argv[1]) as stream:
    result = json.load(stream)
assert result["final_coarse_step"] == 850 and result["aexp"] > 0.04752
PY
fi
git -C "$repo" archive "$rev" provenance/tools/{g434_qumond_parent_later,g434_parent_peak_registration,g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar xf -
printf '%s\n' "Numerical recovery $mode from the verified baryon-only QUMOND parent at z=21.18." \
    'LLF with sound-speed-limited slopes replaces first-order LLF at the restart; pressure_fix remains false.' \
    "effective_namelist=$out/effective.nml; maximum $steps steps from 810; timestep cap 0.0425." \
    "noutput=1 aout=$target tout=1e100 foutput=fbackup=1000000000; no backups." \
    "budget_bytes=$budget free_bytes=$free" > output_policy.txt
if [[ "$mode" == gate ]]; then
    printf '%s\n' 'No new snapshot.' >> output_policy.txt
else
    printf '%s\n' 'One HDF5 snapshot at the first completed step at a>=0.05, estimated 4-6 GiB.' >> output_policy.txt
fi
cat output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt provenance/tools/*.py tests/*.py \
    "$prior/artifacts.sha256" "$prior/summary.json" ramses_final3d > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for key in ${!RAR_@}; do unset "$key"; done
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1 RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null > launcher.log 2>&1
for file in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$file"; then exit 1; fi
done
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#backups[@]}" = 0
test -L output_00002/data_00002.h5
args=()
products=()
if [[ "$mode" == gate ]]; then
    test "${#outputs[@]}" = 1 && test "${outputs[0]}" = output_00002
else
    test "${#outputs[@]}" = 2 && test "${outputs[1]}" = output_00003
    test -f output_00003/COMPLETE && test -s output_00003/data_00003.h5
    test "$(stat -c %s output_00003/data_00003.h5)" -lt "$budget"
    mask=$base/runs/qumond_g434_sources_1764143/ic8/ic_refmap
    printf '%s  %s\n' f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$mask" | sha256sum --strict --status -c -
    args=(--target "$target" --prior-snapshot "$prior/output_00002/data_00002.h5"
          --snapshot "$out/output_00003/data_00003.h5" --ic "$out/ic8/ic_deltab" --mask "$mask")
    products=(output_00003/COMPLETE output_00003/data_00003.h5 output_00003/info_00003.txt)
    sha256sum "$gate/artifacts.sha256" "$mask" >> inputs.sha256
fi
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB \
    provenance/tools/g434_qumond_parent_later.py "$mode" rank_0.log "$prior/summary.json" \
    --timestep 0.0425 --expected-steps "$steps" "${args[@]}" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json launcher.log rank_*.log "${products[@]}" > artifacts.sha256
if [[ "$mode" == gate ]]; then
    echo G434_PARENT_Z21_SONIC_GATE_VERIFIED > COMPLETE
else
    echo G434_PARENT_Z19_SONIC_TARGET_VERIFIED > COMPLETE
fi
