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
prior=$base/runs/g434_qumond_parent_later_1767929
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_parent_z21_sonic_gate.sbatch")
(
    cd "$prior"
    grep -Fxq G434_PARENT_LATER_TARGET_VERIFIED COMPLETE
    sha256sum --strict --status -c inputs.sha256 artifacts.sha256
    grep -Fxq 'llf 0' hydro_method.txt
)
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
out=$base/runs/g434_parent_z21_sonic_gate_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
for name in ic8 ssp ramses_final3d; do ln -s "$prior/$name" "$name"; done
mkdir output_00002
for name in COMPLETE data_00002.h5 info_00002.txt; do ln -s "$prior/output_00002/$name" "output_00002/$name"; done
sed -e 's/^ nrestart=1$/ nrestart=2/' -e 's/^ nstepmax=1511$/ nstepmax=850/' \
    -e 's/^ aout=0.045$/ aout=1.1/' -e 's/^ slope_type=0$/ slope_type=9/' \
    "$prior/effective.nml" > effective.nml
for setting in cosmo=.true. hydro=.true. poisson=.true. pic=.true. sink=.false. rt=.false. \
    sink_AGN=.false. agn=.false. smbh=.false. dust_mass_enabled=.false. cooling=.true. metal=.true. \
    use_mond=.true. use_fftw=.true. levelmin=8 levelmax=9 'm_refine=-1.' "riemann='llf'" \
    slope_type=9 pressure_fix=.false. nrestart=2 nstepmax=850 noutput=1 aout=1.1 tout=1.0d100 \
    foutput=1000000000 fbackup=1000000000 abort_on_mg_nonconvergence=.true.; do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
git -C "$repo" archive "$rev" provenance/tools/{g434_qumond_parent_later,g434_parent_peak_registration,g434_qumond_parent_target,g434_matched_density,g434_matched_thermal,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar xf -
printf '%s\n' 'Numerical recovery gate from the verified baryon-only QUMOND parent at z=21.18.' \
    'LLF with sound-speed-limited slopes replaces first-order LLF at the restart; pressure_fix remains false.' \
    "effective_namelist=$out/effective.nml; 40 steps from 810 to 850; timestep cap 0.0425." \
    'noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1000000000: zero new snapshots or backups.' \
    "budget_bytes=2147483648 free_bytes=$free" > output_policy.txt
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
test "${#outputs[@]}" = 1 && test "${outputs[0]}" = output_00002 && test -L output_00002/data_00002.h5
test "${#backups[@]}" = 0
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB \
    provenance/tools/g434_qumond_parent_later.py gate rank_0.log "$prior/summary.json" \
    --timestep 0.0425 --expected-steps 40 > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json launcher.log rank_*.log > artifacts.sha256
echo G434_PARENT_Z21_SONIC_GATE_VERIFIED > COMPLETE
