#!/bin/bash
#SBATCH --job-name=rar-ref14-q19
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_peak_dual_reference_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_peak_dual_reference_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_peak_dual_reference.sbatch")
trap 'echo "Failed at line $LINENO" >&2' ERR
root=$base/runs/astra_peak_dual_reference_$SLURM_JOB_ID
build=$base/builds/peak_dual_birth_1776473
zoom=$base/initial_conditions/peak_reference_zoom_1781057
prior=$base/runs/peak_dual_l14_1776485
q=$base/runs/peak_ledger_qrun_1781290
l=$base/runs/peak_ledger_run_1781289
mkdir "$root"; cd "$root"
cp "$0" job.sbatch
echo "$rev" > revision.txt
test "$SLURM_NTASKS" = 16
free=$(df -B1 --output=avail . | tail -1)
test "$free" -gt 17179869184
cmp "$build/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_dual_birth_1776473/grammar.sha256")
cmp "$prior/inputs.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_dual_l14_1776485/inputs.sha256")
cmp "$zoom/products.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_reference_zoom_1781057/products.sha256")
(cd "$build";grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE;grep -Fxq NVAR=19 build_options.txt
 grep -Fxq afa416190276818721678593954710ef1351a682 revision.txt;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$prior";grep -Fxq DUAL_MASK_STEP_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256)
(cd "$zoom";grep -Fxq PAIRED_REFERENCE_L14_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 products.sha256)
(cd "$l";grep -Fxq 'REFERENCE_LEDGER_VERIFIED l' COMPLETE;sha256sum --strict --status -c artifacts.sha256)
# Only static input files are used from the older 18-field QUMOND comparison.
for branch in "$q" "$l";do
    (cd "$branch"; sha256sum --strict --status -c inputs.sha256 calibrated.sha256)
done
for branch in q l;do
    work=$zoom/$branch/work
    cmp "$work/music.conf" <(git -C "$repo" show "$rev:provenance/results/peak_reference_zoom_1781057/$branch/work/music.conf")
    grep -Fxq 'force_pnorm = 3.14114237835889814e-11' "$work/music.conf"
    grep -Eq 'cosmology/pnorm = 3\.14114237836e-11[[:space:]]*$' "$work/music.conf_log.txt"
    grep -E 'cosmology/(pnorm|nspec|H0|Omega_m|Omega_b) = |setup/force_pnorm = ' "$work/music.conf_log.txt" > "$branch.norm"
done
cp "$prior"/{registration.json,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,baseline.json,effective.nml} .
cp "$build/source/bin/ramses_final3d" .
cmp ramses_final3d "$prior/ramses_final3d"
sed '/^ ivar_refine=0$/a\ rar_composite_birth=.true.\n rar_birth_level=14\n rar_birth_cut=0.5' "$q/effective.nml" | cmp - effective.nml
for k in 'rar_adaptive_birth=.true.' 'ivar_refine=18' 'rar_birth_level=14' 'rar_birth_cut=0.5';do
    grep -Fxq "$k" <(sed 's/^[[:space:]]*//' "$l/effective.nml")
done
for k in nstepmax=1 nrestart=0 nsubcycle=7*1 levelmin=8 levelmax=14 noutput=1 aout=1.1 tout=1.0d100 \
    foutput=1000000000 fbackup=1000000000 use_mond=.true. use_fftw=.true. abort_on_mg_nonconvergence=.true. \
    hydro=.true. cosmo=.true. metal=.true. cooling=.true. haardt_madau=.true. n_star=1.0 eps_star=0.01 \
    sink=.true. sink_AGN=.true. agn=.true. create_sinks=.true. nsinkmax=8 bondi=.true. Mseed=1.d5 \
    rt=.false. dust_mass_enabled=.false. pressure_fix=.false.;do
    grep -Fxq "$k" <(sed 's/^[[:space:]]*//' effective.nml)
done
ln -s "$l" lcdm
ln -s "$q/ssp" .
for lev in {8..14};do
    printf -v label '%04d' "$lev"
    cmp "$zoom/q/work/wnoise_$label.bin" "$zoom/l/work/wnoise_$label.bin"
    mkdir "ic$lev"
    ln -s "$q/ic$lev"/ic_* "ic$lev/"
    ln -s ic_refmap "ic$lev/ic_pvar_00014"
    cmp "lcdm/ic$lev/ic_pvar_00013" "lcdm/ic$lev/ic_refmap"
    for branch in q l;do
        d=$q
        if [[ $branch == l ]];then d=$l;fi
        for f in ic_refmap ic_deltab ic_velb{x,y,z};do
            test "$d/ic$lev/$f" -ef "$zoom/$branch/ics/level_${label:1}/$f"
        done
    done
done
git -C "$repo" show "$rev:provenance/tools/peak_dual_mask.py" > peak_dual_mask.py
echo "Reference QUMOND L14 19-field startup only, no flux ledger. $root/effective.nml nstepmax=1 noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero snapshots or backups. Budget 8 GiB free=$free bytes." > output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt registration.json baseline.json ramses_final3d *.py ic*/ic_* ssp/* \
    "$zoom"/{q,l}/work/{music.conf,music.conf_log.txt,wnoise_*.bin} *.norm "$zoom/products.sha256" "$build/artifacts.sha256" \
    "$l"/{effective.nml,calibrated.sha256,ic*/ic_pvar_00013} "$q"/{effective.nml,calibrated.sha256} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE PYTHONPATH
py=/home/kjhan/miniconda3/bin/python
level=14
receipt=$base/analysis/peak_reference_mask_1781526
(cd "$receipt"
 grep -Fxq REFERENCE_MASK_VERIFIED COMPLETE
 echo '6f2c59ab592a59b9ceaa571fd76f650bc92364b26d39ec662ceeb40a48c336ca  artifacts.sha256' | sha256sum --strict --status -c -
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cmp "$receipt/registration.json" registration.json
cmp "$receipt/peak_dual_mask.py" peak_dual_mask.py
sha256sum --strict --status -c "$receipt/candidates.sha256"
cp "$receipt/masks.json" .
sha256sum "$receipt/artifacts.sha256" "$receipt/summary.json" masks.json >> inputs.sha256
sha256sum inputs.sha256 masks.json > preflight.sha256
echo MATCHED_REFERENCE_MASK_INPUTS > INPUTS_VERIFIED
test "$(df -B1 --output=avail .|tail -1)" -gt 17179869184
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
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
{ time srun --mpi=pmi2 --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
for f in rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi; done
shopt -s nullglob
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#outputs[@]}" = 0; test "${#backups[@]}" = 0
env -u LD_LIBRARY_PATH "$py" -sB peak_dual_mask.py cross qumond > summary.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 8589934592
sha256sum job.sbatch revision.txt effective.nml output_policy.txt inputs.sha256 timing.txt rank_*.log summary.json masks.json preflight.sha256 INPUTS_VERIFIED > artifacts.sha256
echo REFERENCE_DUAL_MASK_STEP_VERIFIED > COMPLETE
