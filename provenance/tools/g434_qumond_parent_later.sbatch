#!/bin/bash
#SBATCH --job-name=rar-g434-q-parent-later
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=08:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_qumond_parent_later_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_qumond_parent_later_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
mode=${2:?gate or target}
prior=$base/runs/g434_qumond_parent_target_${3:?completed z49 parent}
script=provenance/tools/g434_qumond_parent_later
cmp "$0" <(git -C "$repo" show "$rev:$script.sbatch")
(cd "$prior"; grep -Fxq G434_QUMOND_PARENT_TARGET_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
case "$mode" in
    gate) timestep=${4:-0.085}; steps=${5:-1}; riemann=${6:-hllc}; slope=${7:-2}; target=1.1; budget=536870912;;
    target)
        gate=$base/runs/g434_qumond_parent_later_${4:?verified restart gate}
        (cd "$gate"; grep -Fxq G434_PARENT_LATER_GATE_VERIFIED COMPLETE
         sha256sum --strict --status -c artifacts.sha256)
        test "$(cat "$gate/prior_path.txt")" = "$prior"
        timestep=$(cat "$gate/timestep.txt" 2>/dev/null || printf '0.085\n')
        read -r riemann slope < <(cat "$gate/hydro_method.txt" 2>/dev/null || printf 'hllc 2\n')
        target=${5:-0.05}
        case "$target" in 0.045|0.05) ;; *) exit 2;; esac
        budget=10737418240
        case "$timestep" in
            0.085) steps=600;; 0.0425) steps=1200;; 0.02125) steps=2400;; 0.010625) steps=4800;;
            *) exit 2;;
        esac
        ;;
    *) exit 2;;
esac
case "$timestep" in 0.085|0.0425|0.02125|0.010625) ;; *) exit 2;; esac
[[ "$steps" =~ ^[1-9][0-9]*$ ]]
[[ "$riemann" == hllc || "$riemann" == llf ]]
[[ "$slope" == 2 || "$slope" == 3 || "$slope" == 0 || "$slope" == 9 ]]
if [[ "$slope" == 9 ]]; then test "$riemann" = llf; fi
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt "$budget"
completed=$(/home/kjhan/miniconda3/bin/python -c 'import json,sys; print(json.load(open(sys.argv[1]))["steps"])' "$prior/summary.json")
[[ "$completed" =~ ^[1-9][0-9]*$ ]]
maxstep=$((completed+steps))
out=$base/runs/g434_qumond_parent_later_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf '%s\n' "$prior" > prior_path.txt
printf '%s\n' "$timestep" > timestep.txt
printf '%s %s\n' "$riemann" "$slope" > hydro_method.txt
ln -s "$prior"/{ic8,ssp,ramses_final3d} .
mkdir output_00001
for file in COMPLETE data_00001.h5 info_00001.txt; do
    ln -s "$prior/output_00001/$file" "output_00001/$file"
done
sed -e 's/^ nrestart=0$/ nrestart=1/' -e '/^ outformat=/a\ informat="hdf5"' \
    -e "s/^ nstepmax=600$/ nstepmax=$maxstep/" -e "s/^ aout=0.020$/ aout=$target/" \
    -e "s/^ riemann='hllc'$/ riemann='$riemann'/" -e "s/^ slope_type=2$/ slope_type=$slope/" "$prior/effective.nml" > effective.nml
for line in cosmo=.true. hydro=.true. poisson=.true. pic=.true. sink=.false. rt=.false. sink_AGN=.false. agn=.false. smbh=.false. dust_mass_enabled=.false. cooling=.true. metal=.true. use_mond=.true. use_fftw=.true. levelmin=8 levelmax=9 'm_refine=-1.' "riemann='$riemann'" "slope_type=$slope" pressure_fix=.false. nrestart=1 "nstepmax=$maxstep" noutput=1 "aout=$target" tout=1.0d100 foutput=1000000000 fbackup=1000000000 abort_on_mg_nonconvergence=.true.; do
    grep -Fxq "$line" <(sed 's/^[[:space:]]*//' effective.nml)
done
printf '%s\n' "QUMOND fixed 256 cubed parent continuation, $mode from the verified z49 checkpoint." \
    "Stellar channels and cooling unchanged; sinks and AGN disabled on the unresolved parent mesh." \
    "noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9, no backups." \
    "Gate: no new dump. Target a=$target: one new dump estimated 4-6 GiB, budget 10 GiB." \
    "effective_namelist=$out/effective.nml free_bytes=$free budget_bytes=$budget nstepmax=$maxstep timestep_cap=$timestep riemann=$riemann slope_type=$slope" > output_policy.txt
cat output_policy.txt
git -C "$repo" archive "$rev" provenance/tools/{g434_qumond_parent_later,g434_parent_peak_registration,g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar xf -
mask=$base/runs/qumond_g434_sources_1764143/ic8/ic_refmap
printf '%s  %s\n' f4a4dc07ba59c3734c70802fad086d812de7c5ab3498d592f1123a2698434a37 "$mask" | sha256sum --strict --status -c -
sha256sum job.sbatch revision.txt prior_path.txt timestep.txt hydro_method.txt effective.nml output_policy.txt provenance/tools/*.py tests/*.py "$prior/artifacts.sha256" ramses_final3d "$mask" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for key in ${!RAR_@}; do unset "$key"; done
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1 RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_EVOLVE_DT="$timestep" RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi; done
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#backups[@]}" = 0
args=()
products=()
if [[ "$mode" == gate ]]; then
    test "${#outputs[@]}" = 1
    marker=G434_PARENT_LATER_GATE_VERIFIED
else
    test "${#outputs[@]}" = 2
    test -f output_00002/COMPLETE
    test "$(stat -c %s output_00002/data_00002.h5)" -lt "$budget"
    args=(--target "$target" --prior-snapshot "$prior/output_00001/data_00001.h5"
          --snapshot "$out/output_00002/data_00002.h5" --ic "$out/ic8/ic_deltab"
          --mask "$mask")
    products=(output_00002/COMPLETE output_00002/data_00002.h5 output_00002/info_00002.txt)
    marker=G434_PARENT_LATER_TARGET_VERIFIED
fi
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB "$script.py" "$mode" rank_0.log "$prior/summary.json" --timestep "$timestep" --expected-steps "$steps" "${args[@]}" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 timestep.txt hydro_method.txt summary.json timing.txt rank_*.log "${products[@]}" > artifacts.sha256
echo "$marker" > COMPLETE
