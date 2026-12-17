#!/bin/bash
#SBATCH --job-name=rar-fdm-g434-hjm
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_hjm_parent_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_hjm_parent_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?analysis revision}
mode=${2:?gate or target}
parent=$base/initial_conditions/fdm_g434_parent_ic_1767429
wave=$base/runs/fdm_g434_parent_early_1767511
case "$mode" in
    gate) build_id=${3:?completed build job};;
    target) build_id=${4:?completed build job};;
    *) exit 2;;
esac
[[ $build_id =~ ^[0-9]+$ ]]
build=$base/builds/bimond_rational_$build_id
runner=provenance/tools/fdm_g434_hjm_parent.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
(cd "$parent"; grep -Fxq FDM_GROUP434_COMMON_PHASE_IC_COMPLETE COMPLETE; sha256sum -c --status artifacts.sha256)
(cd "$build"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum -c --status payload.sha256; grep -Fxq "commit $rev" revision.txt)
case "$mode" in
    gate) steps=1; aout=1.1; cap=0.0001; budget=1073741824; policy='No output or backup dumps.';;
    target)
        gate=$base/runs/fdm_g434_hjm_parent_${3:?completed HJM gate}
        (cd "$gate"; grep -Fxq FDM_GROUP434_HJM_GATE_MEASURED COMPLETE; grep -Fxq "$build_id" build_id.txt; sha256sum -c --status artifacts.sha256 inputs.sha256)
        (cd "$wave"; grep -Fxq FDM_GROUP434_L9_Z95_MEASURED COMPLETE; sha256sum -c --status artifacts.sha256)
        steps=128; aout=0.010416666666666666; cap=0.002; budget=8589934592
        policy='One final z95 HDF5 snapshot, estimated 3.9 GB, maximum 8 GiB, no backups.';;
    *) exit 2;;
esac
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt "$budget"
root=$base/runs/fdm_g434_hjm_parent_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$mode" > mode.txt
printf '%s\n' "$build_id" > build_id.txt
cp "$build/revision.txt" executable_revision.txt
cp "$0" job.sbatch
ln -s "$parent/ic" ic8
git -C "$repo" show "$rev:provenance/tools/fdm_g434_parent_reader.nml" > template.nml
sed -e 's/^ initfile(1)=.*/ initfile(1)="ic8"/' -e 's/^ levelmin=9$/ levelmin=8/' -e 's/^ levelmax=9$/ levelmax=8/' \
    -e 's/^ ngridtot=56000000$/ ngridtot=8000000/' -e 's/^ nparttot=2048$/ nparttot=512/' \
    -e "s/^ nstepmax=1$/ nstepmax=$steps/" -e "s/^ aout=1.1$/ aout=$aout/" -e "s/^ aexp_step_limit=0.0001$/ aexp_step_limit=$cap/" \
    -e 's/^ fdm_use_hjm=.false.$/ fdm_use_hjm=.true.\n fdm_first_wave_level=9\n fdm_hjm_qp=.true.\n fdm_kinetic=1/' \
    -e '/^ outformat=/a\ match_aout=.true.' template.nml > effective.nml
for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'poisson=.true.' 'sink=.false.' 'rt=.false.' 'use_fdm=.true.' 'use_mond=.false.' 'use_fftw=.true.' 'levelmin=8' 'levelmax=8' "nstepmax=$steps" "aexp_step_limit=$cap" 'noutput=1' "aout=$aout" 'match_aout=.true.' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' 'cooling=.false.' 'metal=.false.' 'agn=.false.' 'dust_mass_enabled=.false.' 'fdm_use_hjm=.true.' 'fdm_first_wave_level=9' 'fdm_hjm_qp=.true.' 'fdm_kinetic=1'; do
    grep -Fxq " $setting" effective.nml
done
for name in fdm_g434_hjm_parent analyze_qumond_spherical_reference fdm_timestep_convergence; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:tests/check_fdm_clock.py" > check_fdm_clock.py
printf '%s\n' "FDM L8 all-HJM density and unwrapped action, quantum pressure enabled, $mode. Same z99 common phases as the resolved L9 wave. Early adiabatic gas-only hydro control, no stars or black holes." "$policy" "noutput=1 aout=$aout tout=1e100 foutput=fbackup=1e9 effective=$root/effective.nml free_bytes=$free budget_bytes=$budget" > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt mode.txt build_id.txt executable_revision.txt template.nml effective.nml output_policy.txt *.py "$parent/artifacts.sha256" "$build/ramses_final3d" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
for key in ${!RAR_@}; do unset "$key"; done
export RAR_FDM_CLOCK=1
srun --mpi=pmi2 --ntasks=8 --cpu-bind=cores "$build/ramses_final3d" effective.nml > run.log 2>&1
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#backups[@]}" = 0
if [[ $mode == gate ]]; then
    test "${#outputs[@]}" = 0
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fdm_g434_hjm_parent.py gate > hjm.json
else
    test "${#outputs[@]}" = 1
    test -f output_00001/COMPLETE
    test "$(stat -c %s output_00001/data_00001.h5)" -lt "$budget"
    srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fdm_g434_hjm_parent.py target output_00001/data_00001.h5 "$wave/output_00001/data_00001.h5" > hjm.json
fi
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 run.log hjm.json > artifacts.sha256
if [[ $mode == gate ]]; then
    echo FDM_GROUP434_HJM_GATE_MEASURED > COMPLETE
else
    sha256sum output_00001/{COMPLETE,data_00001.h5,info_00001.txt} >> artifacts.sha256
    echo FDM_GROUP434_HJM_Z95_MEASURED > COMPLETE
fi
