#!/bin/bash
#SBATCH --job-name=rar-ddo154-qumond-llf-20myr
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_live_llf_20myr_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_live_llf_20myr_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned runner revision}
runner=provenance/tools/ddo154_live_llf_20myr.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
failed=$base/runs/ddo154_live_disc_response_1767114_1
seed=$base/runs/ddo154_live_qumond_1766999
verification=$base/analysis/ddo154_live_snapshot_verify_1767091
localization=$base/analysis/ddo154_live_energy_localization_1768386
gate=$base/runs/ddo154_live_llf_gate_1768415
build=$base/builds/bimond_rational_1767032
(cd "$failed"; test -e FAILED; sha256sum -c --status inputs.sha256)
(cd "$verification"; grep -Fxq DDO154_POSTVERIFY_COMPLETE COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
(cd "$localization"; grep -Fxq DDO154_LIVE_ENERGY_FAILURE_LOCALIZED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
(cd "$gate"; grep -Fxq DDO154_LIVE_LLF_GATE_MEASURED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256; test "$(cat parent_path.txt)" = "$seed")
(cd "$seed"; sha256sum -c --status inputs.sha256)
(cd "$build"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum -c --status payload.sha256)
budget=8589934592
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt "$budget"
root=$base/runs/ddo154_live_llf_20myr_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$seed" > parent_path.txt
cp "$0" job.sbatch
ln -s "$seed/ic" ic
cp "$failed"/{star_profile_code.dat,hi_profile_code.dat,source_contract.json,seed.json,iorio.txt} .
physics_rev=$(cat "$failed/revision.txt")
printf '%s\n' "$physics_rev" > physics_revision.txt
git -C "$repo" archive "$physics_rev" provenance/tools/{ddo154_live_disc_response,ddo154_live_qumond_seed,analyze_qumond_spherical_reference}.py | tar -xf -
py=/home/kjhan/miniconda3/bin/python
# Evolve the verified LLF setup from the original seed to the common 20 Myr endpoint.
target=$("$py" -c 'import json; a=json.load(open("seed.json")); print("%.17e"%(20.e6*365.25*86400./a["time_unit_s"]))')
sed -e "s/^ tout=.*/ tout=$target/" -e 's/^ nstepmax=2000$/ nstepmax=2000/' \
    -e "s/^ riemann='hllc'$/ riemann='llf'\n slope_type=0/" "$failed/effective.nml" > effective.nml
for line in cosmo=.false. hydro=.true. pic=.false. poisson=.true. static=.false. sink=.false. rt=.false. use_mond=.true. \
    use_fftw=.true. use_fdm=.false. levelmin=8 levelmax=8 nstepmax=2000 noutput=1 aout=1.1 "tout=$target" \
    foutput=1000000000 fbackup=1000000000 cooling=.false. metal=.false. t_star=0. eps_star=0. dust_mass_enabled=.false. \
    "riemann='llf'" slope_type=0 pressure_fix=.false. smallr=1.e-9 courant_factor=0.25 abort_on_mg_nonconvergence=.true.; do
    grep -Fxq " $line" effective.nml
done
printf '%s\n' 'DDO154 isolated QUMOND adiabatic LLF slope-zero response from the original 256-cubed seed. Gas floor, pressure correction, source profiles and physics are unchanged.' \
    "noutput=1 aout=1.1 tout=$target foutput=fbackup=1e9 effective=$root/effective.nml" \
    'One final 20 Myr checkpoint for full raw density/internal-energy and force verification; no backups. Estimated 3.6–4.0 GiB.' \
    "Free bytes=$free budget_bytes=$budget" > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt physics_revision.txt parent_path.txt effective.nml output_policy.txt seed.json source_contract.json \
    *_code.dat iorio.txt ic/ic_* provenance/tools/*.py "$build/ramses_final3d" "$verification/artifacts.sha256" \
    "$localization/artifacts.sha256" "$gate/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
for key in ${!RAR_@}; do unset "$key"; done
export RAR_GLOBAL_INVENTORY=1
srun --mpi=pmi2 --cpu-bind=cores "$build/ramses_final3d" effective.nml > run.log 2>&1
for marker in 'Run completed' 'FFT direct solve DONE'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'ERROR:|FATAL:|Aborting|failed to converge|NaN/Inf detected|NaN detected|eint_min=[[:space:]]*-' run.log; then exit 1; fi
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#outputs[@]}" = 1 && test "${#backups[@]}" = 0
test -f output_00001/COMPLETE
test "$(stat -c %s output_00001/data_00001.h5)" -lt "$budget"
env -u LD_LIBRARY_PATH "$py" -sB provenance/tools/ddo154_live_disc_response.py
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 run.log verified.json disc_response.csv output_00001/{COMPLETE,data_00001.h5,info_00001.txt} > artifacts.sha256
echo DDO154_LIVE_LLF_20MYR_MEASURED > COMPLETE
