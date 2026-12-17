#!/bin/bash
#SBATCH --job-name=rar-g434-q-parent
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_qumond_parent_target_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_qumond_parent_target_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full source revision}
mode=${2:?gate or target}
script=provenance/tools/g434_qumond_parent_target
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$script.sbatch")
donor=$base/runs/qumond_g434_sources_1764143
stage=$base/runs/qumond_g434_sources_1763309
(cd "$donor"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE; sha256sum -c --status inputs.sha256 parents.sha256)
(cd "$stage"; grep -Fxq G434_QUMOND_COUPLED_INPUTS_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256)
case "$mode" in
    gate) steps=2; target=1.1; budget=1073741824 ;;
    target)
        gate=$base/runs/g434_qumond_parent_target_${3:?successful gate job}
        (cd "$gate"; grep -Fxq G434_QUMOND_PARENT_GATE_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256)
        test "$(cat "$gate/revision.txt")" = "$rev"
        steps=600; target=0.020; budget=8589934592
        ;;
    *) exit 2 ;;
esac
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt "$budget"
out=$base/runs/g434_qumond_parent_target_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
cp "$donor/ramses_final3d" .
ln -s "$stage/ssp" ssp
mkdir ic8
for name in ic_deltab ic_velbx ic_velby ic_velbz ic_pvar_00001 ic_pvar_00002 ic_pvar_00003; do
    ln -s "$donor/ic8/$name" ic8/"$name"
done
# A parent target-selection run starts from the level-8 gas alone.
# Keep the old refinement mask external, for comparison after evolution.
sed -e "s/^ nstepmax=4$/ nstepmax=$steps/" \
    -e 's/^ levelmax=13$/ levelmax=9/' \
    -e 's/^ ngridtot=40000000$/ ngridtot=8000000/' \
    -e 's/^ sink=.true.$/ sink=.false./' -e 's/^ sink_AGN=.true.$/ sink_AGN=.false./' \
    -e 's/^ agn=.true.$/ agn=.false./' -e 's/^ smbh=.true.$/ smbh=.false./' \
    -e 's/^ bondi=.true.$/ bondi=.false./' -e 's/^ create_sinks=.true.$/ create_sinks=.false./' \
    -e 's/^ nsubcycle=6\*1$/ nsubcycle=2*1/' \
    -e 's/^ nexpand=6\*0$/ nexpand=2*0/' \
    -e '/^ initfile([2-5])=/d' -e 's/^ m_refine=.*$/ m_refine=-1./' \
    -e 's/^ foutput=4$/ foutput=1000000000/' \
    -e "s/^ aout=1.1$/ aout=$target/" "$donor/effective.nml" > effective.nml
for field in cosmo=.true. hydro=.true. pic=.true. poisson=.true. sink=.false. rt=.false. \
    "radiation_transport='none'" levelmin=8 levelmax=9 ngridtot=8000000 ngridmax_auto=.false. \
    'nsubcycle=2*1' 'm_refine=-1.' 'ic_refmap_fixed=.false.' "nstepmax=$steps" noutput=1 \
    "aout=$target" tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    use_mond=.true. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
    "riemann='hllc'" pressure_fix=.false. cooling=.true. metal=.true. sink_AGN=.false. agn=.false. smbh=.false. bondi=.false. \
    create_sinks=.false. dust_mass_enabled=.false.; do
    grep -Fxq "$field" <(sed 's/^[[:space:]]*//' effective.nml)
done
test "$(grep -c '^ initfile(' effective.nml)" = 1
printf '%s\n' "Independent density peak selection, $mode, fixed 256 cubed parent mesh with an unused L9 slot required by composite stage history." \
    "Stellar channels and cooling enabled; sinks and AGN disabled because the parent Bondi aperture is unresolved." \
    "effective_namelist=$out/effective.nml" "noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9" \
    "gate: no full dumps; target: one HDF5 dump estimated 4-6 GiB, cap 8 GiB; no backups" \
    "budget_bytes=$budget free_bytes=$free nstepmax=$steps" > output_policy.txt
cat output_policy.txt
git -C "$repo" archive "$rev" provenance/tools/{g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar -xf -
sha256sum job.sbatch revision.txt ramses_final3d effective.nml output_policy.txt provenance/tools/*.py tests/*.py \
    "$donor/inputs.sha256" "$stage/artifacts.sha256" "$donor/ic8/ic_refmap" ic8/ic_* ssp/* > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_EVOLVE_DT=0.085 RAR_COOLING_FRW_INTEGRAL=1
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
args=()
products=()
if [[ "$mode" == gate ]]; then
    test -z "$(find . -maxdepth 1 -type d -name 'output_*' -print -quit)"
    marker=G434_QUMOND_PARENT_GATE_VERIFIED
else
    test "$(find . -maxdepth 1 -type d -name 'output_*' -printf '%f\n')" = output_00001
    test -f output_00001/COMPLETE
    test -s output_00001/data_00001.h5
    test "$(stat -c %s output_00001/data_00001.h5)" -lt "$budget"
    args=(--initial "$out/ic8/ic_deltab" --mask "$donor/ic8/ic_refmap" --snapshot "$out/output_00001/data_00001.h5")
    products=(output_00001/COMPLETE output_00001/data_00001.h5 output_00001/info_00001.txt)
    marker=G434_QUMOND_PARENT_TARGET_VERIFIED
fi
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB "$script.py" "$mode" rank_0.log "${args[@]}" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json timing.txt rank_*.log "${products[@]}" > artifacts.sha256
printf '%s\n' "$marker" > COMPLETE
