#!/bin/bash
#SBATCH --job-name=rar-q-peak-l13-checkpoint
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=320G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_peak_l13_checkpoint_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_peak_l13_checkpoint_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?full source revision}
gate_id=${2:?verified QUMOND L13 reader job}
[[ "$gate_id" =~ ^[0-9]+$ ]]
runner=provenance/tools/qumond_peak_l13_checkpoint.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
gate=$base/runs/qumond_peak_l13_gate_$gate_id
(cd "$gate"; grep -Fxq QUMOND_PEAK_L13_NATIVE_READER_VERIFIED COMPLETE; sha256sum -c --strict --status inputs.sha256 artifacts.sha256)
free=$(df -B1 --output=avail "$base" | tail -1)
budget=25769803776
test "$free" -gt "$((2*budget))"
root=$base/runs/qumond_peak_l13_checkpoint_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$gate" > gate_path.txt
cp "$0" job.sbatch
cp "$gate/registration.json" registration.json
ln -s "$gate/ramses_final3d" ramses_final3d
ln -s "$gate/ssp" ssp
for level in 8 9 10 11 12 13; do ln -s "$gate/ic$level" "ic$level"; done
for name in qumond_g434_sources qumond_peak_checkpoint lcdm_g205_spatial_refinement_z49 lcdm_g434_music_replay; do git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"; done
for name in check_qumond_cosmo_step check_grafic_zoom_reader; do git -C "$repo" show "$rev:tests/$name.py" > "$name.py"; done
sed -e 's/^ nstepmax=1$/ nstepmax=4/' -e 's/^ foutput=1000000000$/ foutput=4/' "$gate/effective.nml" > effective.nml
for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.true.' 'sink=.true.' 'poisson=.true.' 'use_mond=.true.' 'use_fftw=.true.' \
    'nrestart=0' 'nstepmax=4' 'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=4' 'fbackup=1000000000' \
    "outformat='hdf5'" 'levelmin=8' 'levelmax=13' 'ngridtot=40000000' 'nsubcycle=6*1' \
    'm_refine=262144.,32768.,4096.,512.,64.' 'ic_refmap_fixed=.false.' 'abort_on_mg_nonconvergence=.true.' 'sink_AGN=.true.' 'agn=.true.' \
    'cooling=.true.' 'metal=.true.' 'rt=.false.' 'dust_mass_enabled=.false.'; do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
printf '%s\n' \
    'Four-step, fresh-start QUMOND L13 pilot from the verified initial conditions. Baryon-only GR-derived transfer is phenomenological.' \
    'A single HDF5 checkpoint at coarse step 4 is required for a subsequent verified restart. No backups.' \
    'Stellar formation and channel feedback, cooling and AGN controls match the reader. Dust and radiation transport are disabled.' \
    "Effective namelist=$root/effective.nml; noutput=1 aout=1.1 tout=1e100 foutput=4 fbackup=1e9 nstepmax=4." \
    "One dump; previous 72-million-leaf snapshot 15.43 GB. Total output/log budget 24 GiB; available bytes=$free." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt gate_path.txt registration.json effective.nml output_policy.txt *.py "$gate/inputs.sha256" "$gate/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.01 RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.000244140625 RAR_NATIVE_SINK_CLOUD_WIDTH=0.000244140625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi
done
shopt -s nullglob
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#outputs[@]}" = 1 && test "${outputs[0]}" = output_00001 && test "${#backups[@]}" = 0
test -f output_00001/COMPLETE && test -s output_00001/data_00001.h5
test "$(du -sb "$root" | cut -f1)" -lt "$budget"
py=/home/kjhan/miniconda3/bin/python3
env -u LD_LIBRARY_PATH "$py" -B qumond_g434_sources.py audit rank_0.log --expected-steps 4 --timestep-cap 0.01 --adaptive --registration registration.json > summary.json
env -u LD_LIBRARY_PATH "$py" -B -c 'import json; p=json.load(open("summary.json")); assert abs(p["gas_mass"]-1.)<1e-5, p["gas_mass"]'
env -u LD_LIBRARY_PATH "$py" -B qumond_peak_checkpoint.py > coverage.json
sha256sum -c --status inputs.sha256
(cd "$gate"; sha256sum -c --strict --status inputs.sha256 artifacts.sha256)
sha256sum output_00001/{COMPLETE,data_00001.h5} > checkpoint.sha256
sha256sum inputs.sha256 summary.json coverage.json checkpoint.sha256 timing.txt rank_*.log > artifacts.sha256
echo QUMOND_PEAK_L13_FOUR_STEP_CHECKPOINT_VERIFIED > COMPLETE
