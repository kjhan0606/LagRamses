#!/bin/bash
#SBATCH --job-name=rar-ddo154-live-20myr
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --array=0-2
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_live_disc_response_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_live_disc_response_%A_%a.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
level=${2:-7}
[[ "$level" == 7 || "$level" == 8 ]]
dark_job=${3:-1767047}
qumond_job=${4:-1766980}
qumond_verification=${5:-}
flux=${6:-hllc}
[[ "$flux" == hllc || "$flux" == llf ]]
mesh=$((2**level))
budget=$((2*1024**3))
expected="0.45-0.50 GiB"
if [[ "$level" == 8 ]]; then budget=$((8*1024**3)); expected="3.6-4.0 GiB"; fi
tool=provenance/tools/ddo154_live_disc_response
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
build=$base/builds/bimond_rational_1767032
(cd "$build"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum --strict --status -c payload.sha256)
task=${SLURM_ARRAY_TASK_ID:?}
case "$task" in
  0) parent=$base/runs/ddo154_live_dark_${dark_job}_0; marker=DDO154_LIVE_DARK_VERIFIED;;
  1) parent=$base/runs/ddo154_live_qumond_${qumond_job}; marker=DDO154_LIVE_QUMOND_VERIFIED;;
  2) parent=$base/runs/ddo154_live_dark_${dark_job}_2; marker=DDO154_LIVE_DARK_VERIFIED;;
  *) exit 2;;
esac
if [[ "$task" == 1 && -n "$qumond_verification" ]]; then
    verification=$base/analysis/ddo154_live_snapshot_verify_$qumond_verification
    (cd "$verification"; grep -Fxq DDO154_POSTVERIFY_COMPLETE COMPLETE
     grep -Fq "  $parent/output_00001/data_00001.h5" inputs.sha256
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    (cd "$parent"; sha256sum --strict --status -c inputs.sha256)
    receipt=$verification/artifacts.sha256
else
    (cd "$parent"; grep -Fxq "$marker" COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    receipt=$parent/artifacts.sha256
fi
if [[ "$flux" == llf ]]; then
    [[ "$level" == 8 && "$task" != 2 ]]
    llf_gate=$base/runs/ddo154_live_llf_gate_${7:?verified LLF positivity gate}
    (cd "$llf_gate"; grep -Fxq DDO154_LIVE_LLF_GATE_MEASURED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
    grep -Fxq "$base/runs/ddo154_live_qumond_${qumond_job}" "$llf_gate/parent_path.txt"
fi
root=$base/runs/ddo154_live_disc_response_${SLURM_ARRAY_JOB_ID:?}_$task
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt "$((3*budget))"
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{ddo154_live_disc_response,ddo154_live_qumond_seed,analyze_qumond_spherical_reference}.py |tar xf -
ln -s "$parent/ic" ic
cp "$parent"/{star_profile_code.dat,hi_profile_code.dat,seed.json,source_contract.json} .
if [[ "$task" != 1 ]]; then cp "$parent/halo_density_code.dat" .; fi
cp /home/kjhan/BackUP/rar/data/littlethings/iorio2017/ddo154_onlinetab.txt iorio.txt
echo '203c7398ea8b0eee70d5d8d2855595e543512d5cf14d751f290b1376c73b5853  iorio.txt' | sha256sum -c -
target=$(/home/kjhan/miniconda3/bin/python -c 'import json; a=json.load(open("seed.json")); print("%.17e"%(20.e6*365.25*86400./a["time_unit_s"]))')
sed -e 's/^ nstepmax=1$/ nstepmax=2000/' -e "s/^ tout=1.0d100$/ tout=$target/" \
    -e 's/^ foutput=1$/ foutput=1000000000/' "$parent/effective.nml" > effective.nml
for line in cosmo=.false. hydro=.true. pic=.false. poisson=.true. static=.false. sink=.false. rt=.false. "levelmin=$level" "levelmax=$level" nstepmax=2000 noutput=1 aout=1.1 "tout=$target" foutput=1000000000 fbackup=1000000000 cooling=.false. metal=.false. t_star=0. eps_star=0. dust_mass_enabled=.false.; do
    grep -Fxq " $line" effective.nml
done
if [[ "$flux" == llf ]]; then
    sed -i -e "s/^ riemann='hllc'$/ riemann='llf'\\n slope_type=0/" effective.nml
    for line in "riemann='llf'" slope_type=0 pressure_fix=.false. use_fftw=.true. abort_on_mg_nonconvergence=.true.; do
        grep -Fxq " $line" effective.nml
    done
fi
printf '%s\n' "Live $mesh cubed isolated disc, 20 Myr adiabatic response, $flux flux. Parent seed $parent." \
    "noutput=1, aout=1.1, tout=$target, foutput=fbackup=1e9, one final snapshot expected $expected, cap $budget bytes, no backups." \
    "effective=$root/effective.nml, available bytes=$free" > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt seed.json source_contract.json *_code.dat iorio.txt ic/ic_* provenance/tools/*.py "$build/ramses_final3d" "$receipt" > inputs.sha256
if [[ "$flux" == llf ]]; then sha256sum "$llf_gate/artifacts.sha256" >> inputs.sha256; fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
for key in ${!RAR_@}; do unset "$key"; done
export RAR_GLOBAL_INVENTORY=1
if [[ "$task" == 2 ]]; then export RAR_FDM_CLOCK=1; fi
srun --mpi=pmi2 --cpu-bind=cores "$build/ramses_final3d" effective.nml > run.log 2>&1
for marker in 'Run completed' 'FFT direct solve DONE'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'ERROR:|FATAL:|Aborting|failed to converge|NaN/Inf detected|NaN detected|FDM WARNING' run.log; then exit 1; fi
if [[ "$flux" == llf ]] && grep -Eiq 'eint_min=[[:space:]]*-' run.log; then exit 1; fi
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#outputs[@]}" = 1
test "${#backups[@]}" = 0
test -f output_00001/COMPLETE
test "$(stat -c %s output_00001/data_00001.h5)" -lt "$budget"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 run.log verified.json disc_response.csv output_00001/{COMPLETE,data_00001.h5,info_00001.txt} > artifacts.sha256
echo DDO154_NATIVE_DISC_RESPONSE_VERIFIED > COMPLETE
