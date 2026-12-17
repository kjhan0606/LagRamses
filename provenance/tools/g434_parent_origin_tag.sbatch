#!/bin/bash
#SBATCH --job-name=rar-g434-q-origin-tag
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_parent_origin_tag_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_parent_origin_tag_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned source revision}
mode=${2:?gate or target}
parent=$base/runs/g434_qumond_parent_target_1766830
registration=$base/analysis/g434_parent_peak_registration_1766875
script=provenance/tools/g434_parent_origin_tag
cmp "$0" <(git -C "$repo" show "$rev:$script.sbatch")
(cd "$parent"; grep -Fxq G434_QUMOND_PARENT_TARGET_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$registration"; grep -Fxq G434_PARENT_PEAK_REGISTRATION_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
case "$mode" in
  gate) steps=2; target=1.1; budget=$((512*1024**2));;
  target)
    gate=$base/runs/g434_parent_origin_tag_${3:?completed origin gate}
    (cd "$gate"; grep -Fxq G434_PARENT_ORIGIN_GATE_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
    steps=600; target=0.020; budget=$((8*1024**3));;
  *) exit 2;;
esac
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt "$((budget+128*1024**2))"
out=$base/runs/g434_parent_origin_tag_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
ln -s "$parent"/{ramses_final3d,ssp} .
mkdir ic8
for name in ic_deltab ic_velbx ic_velby ic_velbz ic_pvar_00001 ic_pvar_00002 ic_pvar_00003; do ln -s "$parent/ic8/$name" ic8/"$name"; done
sed -e "s/^ nstepmax=600$/ nstepmax=$steps/" -e "s/^ aout=0.020$/ aout=$target/" "$parent/effective.nml" > effective.nml
for line in cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.false. rt=.false. metal=.true. cooling=.true. \
             levelmin=8 levelmax=9 'm_refine=-1.' nrestart=0 "nstepmax=$steps" noutput=1 "aout=$target" \
             foutput=1000000000 fbackup=1000000000 tout=1.0d100 use_mond=.true. use_fftw=.true. \
             "riemann='hllc'" pressure_fix=.false. dust_mass_enabled=.false. abort_on_mg_nonconvergence=.true.; do
    grep -Fxq "$line" <(sed 's/^[[:space:]]*//' effective.nml)
done
printf '%s\n' "Origin tag on the independent fixed 256 cubed QUMOND parent. Mode $mode, original density and velocity fields." \
    "Reserved passive scalar slot 18 marks a sphere of four parent cells around the strongest initial peak." \
    "Stellar and cooling channels unchanged. Sink, AGN, dust and ray tracing disabled on unresolved parent." \
    "noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9. Gate: no new dump. Target: one z49 dump, estimated 3.63 GB." \
    "Expected tracer file 67 MB; snapshot budget $budget bytes. Effective=$out/effective.nml free=$free" > output_policy.txt
cat output_policy.txt
git -C "$repo" archive "$rev" provenance/tools/{g434_parent_origin_tag,g434_parent_peak_registration,g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
py=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests" "$py" -sB "$script.py" prepare "$parent/ic8" "$registration/registration.json" "$out/ic8/ic_pvar_00013" "$out/origin_mask.json"
if [[ "$mode" == target ]]; then cmp origin_mask.json "$gate/origin_mask.json"; cmp ic8/ic_pvar_00013 "$gate/ic8/ic_pvar_00013"; fi
sha256sum job.sbatch revision.txt effective.nml output_policy.txt origin_mask.json provenance/tools/*.py tests/*.py ic8/ic_* "$parent/artifacts.sha256" "$registration/artifacts.sha256" ramses_final3d > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for key in ${!RAR_@}; do unset "$key"; done
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1 RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_EVOLVE_DT=0.085 RAR_COOLING_FRW_INTEGRAL=1 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_Abort' "$f"; then exit 1; fi; done
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#backups[@]}" = 0
args=(); products=()
if [[ "$mode" == gate ]]; then
    test "${#outputs[@]}" = 0; marker=G434_PARENT_ORIGIN_GATE_VERIFIED
else
    test "${#outputs[@]}" = 1
    test -f output_00001/COMPLETE
    test "$(stat -c %s output_00001/data_00001.h5)" -lt "$budget"
    args=(--snapshot "$out/output_00001/data_00001.h5" --reference-snapshot "$parent/output_00001/data_00001.h5" --reference-summary "$parent/summary.json")
    products=(output_00001/COMPLETE output_00001/data_00001.h5 output_00001/info_00001.txt)
    marker=G434_PARENT_ORIGIN_TARGET_MEASURED
fi
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests" "$py" -sB "$script.py" verify "$mode" rank_0.log origin_mask.json "${args[@]}" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json timing.txt rank_*.log "${products[@]}" > artifacts.sha256
echo "$marker" > COMPLETE
