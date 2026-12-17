#!/bin/bash
#SBATCH --job-name=rar-fdm-g434-restart
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_parent_restart_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_parent_restart_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full analysis revision}
representation=${2:?wave, hjm, or hjm9}
mode=${3:?gate or target}
runner=provenance/tools/fdm_g434_parent_restart.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
case "$representation" in
  wave) parent=$base/runs/fdm_g434_parent_early_1767511; marker=FDM_GROUP434_L9_Z95_MEASURED; donor=$base/builds/bimond_rational_1766507; mesh=9; ranks=32; output_budget=42949672960; estimate='31.2 GB';;
  hjm) parent=$base/runs/fdm_g434_hjm_parent_1767621; marker=FDM_GROUP434_HJM_Z95_MEASURED; donor=$base/builds/bimond_rational_1767608; mesh=8; ranks=8; output_budget=8589934592; estimate='3.9 GB';;
  hjm9) parent=$base/runs/fdm_g434_hjm_matched_mesh_1768094; marker=FDM_GROUP434_L9_HJM_Z95_MEASURED; donor=$base/builds/bimond_rational_1767608; mesh=9; ranks=32; output_budget=42949672960; estimate='31.2 GB';;
  *) exit 2;;
esac
native=$representation
if [[ $representation == hjm9 ]]; then native=hjm; fi
test "$SLURM_NTASKS" = "$ranks"
(cd "$parent"; grep -Fxq "$marker" COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
(cd "$donor"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum -c --status payload.sha256)
test "$(head -1 "$parent/executable_revision.txt" | sed 's/^commit //')" = "$(head -1 "$donor/revision.txt" | sed 's/^commit //')"
digest=$(awk '$2=="ramses_final3d"{print $1}' "$donor/payload.sha256")
grep -Fxq "$digest  $donor/ramses_final3d" "$parent/inputs.sha256"
case "$mode" in
    gate) build_id=${4:?completed restart build};;
    target) build_id=${5:?completed restart build};;
    *) exit 2;;
esac
[[ $build_id =~ ^[0-9]+$ ]]
build_root=$base/builds/fdm_g434_restart_$build_id
build=$build_root/$native
(cd "$build_root"; grep -Fxq FDM_RESTART_BUILD_PAIR_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256)
(cd "$build"; grep -Fxq FDM_RESTART_RELINK_VERIFIED COMPLETE; sha256sum -c --status payload.sha256; grep -Fxq "$donor" donor_path.txt)
cmp "$build/donor_revision.txt" "$donor/revision.txt"
case "$mode" in
  gate) steps=22; target=1.1; budget=1073741824; policy='No new snapshots or backups; output_00001 links to validated prior checkpoint.';;
  target)
    gate=$base/runs/fdm_g434_parent_restart_${4:?completed native restart gate}
    (cd "$gate"; grep -Fxq FDM_GROUP434_RESTART_GATE_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256; grep -Fxq "$representation" representation.txt; grep -Fxq "$build_id" build_id.txt)
    steps=128; target=0.011511148041794801; budget=$output_budget
    policy="One new final HDF5 snapshot at the matched Group 434 epoch a=0.011511148041794801, estimated $estimate; no backups.";;
  *) exit 2;;
esac
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt "$budget"
root=$base/runs/fdm_g434_parent_restart_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$representation" > representation.txt
printf '%s\n' "$mode" > mode.txt
printf '%s\n' "$parent" > parent_path.txt
printf '%s\n' "$build_id" > build_id.txt
cp "$build/donor_revision.txt" executable_revision.txt
cp "$build_root/revision.txt" restart_patch_revision.txt
cp "$0" job.sbatch
ln -s "$parent/ic$mesh" "ic$mesh"
mkdir output_00001
for file in COMPLETE data_00001.h5 info_00001.txt; do ln -s "$parent/output_00001/$file" "output_00001/$file"; done
sed -e 's/^ nrestart=0$/ nrestart=1/' -e "s/^ nstepmax=128$/ nstepmax=$steps/" \
    -e "s/^ aout=0.010416666666666666$/ aout=$target/" \
    -e '/^ outformat=/a\ informat="hdf5"' "$parent/effective.nml" > effective.nml
for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'poisson=.true.' 'sink=.false.' 'rt=.false.' 'use_fdm=.true.' 'use_mond=.false.' 'use_fftw=.true.' "levelmin=$mesh" "levelmax=$mesh" 'nrestart=1' "nstepmax=$steps" 'noutput=1' "aout=$target" 'match_aout=.true.' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' 'cooling=.false.' 'metal=.false.' 'agn=.false.' 'dust_mass_enabled=.false.' 'abort_on_mg_nonconvergence=.true.'; do grep -Fxq " $setting" effective.nml; done
if [[ $native == wave ]]; then grep -Fxq ' fdm_use_hjm=.false.' effective.nml; else grep -Fxq ' fdm_use_hjm=.true.' effective.nml; grep -Fxq ' fdm_hjm_qp=.true.' effective.nml; fi
for name in fdm_g434_parent_restart fdm_g434_hjm_matched_mesh fdm_g434_hjm_parent fdm_g434_parent_early fdm_g434_phase_resolution qumond_parent_spectra lcdm_g434_music_replay analyze_qumond_spherical_reference fdm_timestep_convergence; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:tests/check_fdm_clock.py" > check_fdm_clock.py
printf '%s\n' "Restart the verified z95 FDM $representation adiabatic parent. Active fields and native representation match the earlier run." "$policy" \
    "noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9 effective=$root/effective.nml free_bytes=$free budget_bytes=$budget" > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt representation.txt mode.txt parent_path.txt build_id.txt executable_revision.txt restart_patch_revision.txt effective.nml output_policy.txt *.py \
    "$parent/artifacts.sha256" "$build_root/artifacts.sha256" "$build/ramses_final3d" > inputs.sha256
if [[ $mode == target ]]; then sha256sum "$gate/artifacts.sha256" >> inputs.sha256; fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
for key in ${!RAR_@}; do unset "$key"; done
export RAR_FDM_CLOCK=1 RAR_HDF5_PRESERVE_HILBERT=1
srun --mpi=pmi2 --ntasks="$ranks" --cpu-bind=cores "$build/ramses_final3d" effective.nml > run.log 2>&1
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#backups[@]}" = 0
py=/home/kjhan/miniconda3/bin/python
products=()
if [[ $mode == gate ]]; then
    test "${#outputs[@]}" = 1
    env -u LD_LIBRARY_PATH "$py" -B fdm_g434_parent_restart.py gate "$representation" output_00001/data_00001.h5 > restart.json
    complete=FDM_GROUP434_RESTART_GATE_VERIFIED
else
    test "${#outputs[@]}" = 2
    test -f output_00002/COMPLETE
    test "$(stat -c %s output_00002/data_00002.h5)" -lt "$budget"
    srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B fdm_g434_parent_restart.py target "$representation" output_00001/data_00001.h5 "$target" output_00002/data_00002.h5 > restart.json
    if [[ $representation == wave ]]; then
        source=$base/initial_conditions/fdm_g434_parent_ic_1767429
        srun --ntasks=1 --cpus-per-task=2 env -u LD_LIBRARY_PATH "$py" -B fdm_g434_parent_early.py output_00002/data_00002.h5 "$source/ic" 21 "$target" > wave.json
        products+=(wave.json)
    elif [[ $representation == hjm9 ]]; then
        wave=$base/runs/fdm_g434_parent_restart_1767746
        coarse=$base/analysis/fdm_g434_z86_compare_1767748
        (cd "$wave"; grep -Fxq FDM_GROUP434_Z86_RESTART_MEASURED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
        (cd "$coarse"; grep -Fxq FDM_GROUP434_Z86_HJM_WAVE_COMPARED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
        srun --ntasks=1 --cpus-per-task=2 env -u LD_LIBRARY_PATH "$py" -B fdm_g434_hjm_matched_mesh.py \
            output_00002/data_00002.h5 "$wave/output_00002/data_00002.h5" "$coarse/comparison.json" "$wave/run.log" --start 21 > comparison.json
        sha256sum "$wave/artifacts.sha256" "$coarse/artifacts.sha256" >> inputs.sha256
        products+=(comparison.json)
    fi
    products+=(output_00002/{COMPLETE,data_00002.h5,info_00002.txt})
    complete=FDM_GROUP434_Z86_RESTART_MEASURED
fi
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 run.log restart.json "${products[@]}" > artifacts.sha256
echo "$complete" > COMPLETE
