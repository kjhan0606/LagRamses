#!/bin/bash
#SBATCH --job-name=rar-fdm-g434-hjm-l9
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=02:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_hjm_matched_mesh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_hjm_matched_mesh_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full analysis revision}
mode=${2:?gate or target}
runner=provenance/tools/fdm_g434_hjm_matched_mesh.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
parent=$base/initial_conditions/fdm_g434_parent_resample_1767450
wave=$base/runs/fdm_g434_parent_early_1767511
coarse=$base/runs/fdm_g434_hjm_parent_1767621
build=$base/builds/bimond_rational_1767608
(cd "$parent"; grep -Fxq FDM_GROUP434_L9_IC_COMPLETE COMPLETE; sha256sum -c --status artifacts.sha256)
(cd "$wave"; grep -Fxq FDM_GROUP434_L9_Z95_MEASURED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
(cd "$coarse"; grep -Fxq FDM_GROUP434_HJM_Z95_MEASURED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
(cd "$build"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum -c --status payload.sha256)
grep -Fxq "$parent" "$wave/parent_path.txt"
cmp "$build/revision.txt" "$coarse/executable_revision.txt"
case "$mode" in
    gate) steps=1; target=1.1; cap=0.0001; budget=1073741824; policy='No snapshots or backups.';;
    target)
        gate=$base/runs/fdm_g434_hjm_matched_mesh_${3:?verified L9 HJM reader gate}
        (cd "$gate"; grep -Fxq FDM_GROUP434_L9_HJM_GATE_MEASURED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
        steps=128; target=0.010416666666666666; cap=0.002; budget=42949672960
        policy='One z95 HDF5 snapshot estimated 31.2 GB, maximum 40 GiB; no backups.'
        ;;
    *) exit 2;;
esac
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt "$budget"
root=$base/runs/fdm_g434_hjm_matched_mesh_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$mode" > mode.txt
printf '%s\n' "$parent" > parent_path.txt
cp "$build/revision.txt" executable_revision.txt
cp "$0" job.sbatch
ln -s "$parent/ic" ic9
sed -e "s/^ nstepmax=128$/ nstepmax=$steps/" -e "s/^ aexp_step_limit=0.002$/ aexp_step_limit=$cap/" \
    -e "s/^ aout=0.010416666666666666$/ aout=$target/" \
    -e 's/^ fdm_use_hjm=.false.$/ fdm_use_hjm=.true.\n fdm_first_wave_level=10\n fdm_hjm_qp=.true.\n fdm_kinetic=1/' \
    "$wave/effective.nml" > effective.nml
for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'poisson=.true.' 'sink=.false.' 'rt=.false.' \
    'use_fdm=.true.' 'use_mond=.false.' 'use_fftw=.true.' 'levelmin=9' 'levelmax=9' 'ngridtot=56000000' \
    "nstepmax=$steps" "aexp_step_limit=$cap" 'noutput=1' "aout=$target" 'match_aout=.true.' 'tout=1.0d100' \
    'foutput=1000000000' 'fbackup=1000000000' 'cooling=.false.' 'metal=.false.' 'agn=.false.' 'dust_mass_enabled=.false.' \
    'fdm_use_hjm=.true.' 'fdm_first_wave_level=10' 'fdm_hjm_qp=.true.' 'fdm_kinetic=1' 'fdm_hybrid=.false.' \
    'fdm_composite_kinetic=.false.' 'abort_on_mg_nonconvergence=.true.'; do
    grep -Fxq " $setting" effective.nml
done
for name in fdm_g434_hjm_matched_mesh fdm_g434_hjm_parent analyze_qumond_spherical_reference fdm_timestep_convergence; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:tests/check_fdm_clock.py" > check_fdm_clock.py
printf '%s\n' "L9 all-HJM with identical L9 initial fields and gas settings as the existing wave trial, $mode. The HJM-clock corrected executable is the one used by the L8 HJM comparison." \
    "$policy" "noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9 effective=$root/effective.nml free_bytes=$free budget_bytes=$budget" > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt mode.txt executable_revision.txt parent_path.txt effective.nml output_policy.txt *.py \
    "$parent/artifacts.sha256" "$wave/artifacts.sha256" "$coarse/artifacts.sha256" "$build/ramses_final3d" > inputs.sha256
if [[ "$mode" == target ]]; then sha256sum "$gate/artifacts.sha256" >> inputs.sha256; fi
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
for key in ${!RAR_@}; do unset "$key"; done
export RAR_FDM_CLOCK=1
srun --mpi=pmi2 --ntasks=32 --cpu-bind=cores "$build/ramses_final3d" effective.nml > run.log 2>&1
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#backups[@]}" = 0
py=/home/kjhan/miniconda3/bin/python
products=()
if [[ $mode == gate ]]; then
    test "${#outputs[@]}" = 0
    env -u LD_LIBRARY_PATH "$py" -B - <<'PY' > comparison.json
import json
from pathlib import Path
from fdm_g434_hjm_parent import verify_clock
print(json.dumps(verify_clock(Path('run.log').read_text(),1,levelmin=9),indent=2,allow_nan=False))
PY
    marker=FDM_GROUP434_L9_HJM_GATE_MEASURED
else
    test "${#outputs[@]}" = 1
    test -f output_00001/COMPLETE
    test "$(stat -c %s output_00001/data_00001.h5)" -lt "$budget"
    srun --ntasks=1 --cpus-per-task=2 env -u LD_LIBRARY_PATH "$py" -B fdm_g434_hjm_matched_mesh.py \
        output_00001/data_00001.h5 "$wave/output_00001/data_00001.h5" "$coarse/hjm.json" "$wave/run.log" > comparison.json
    products+=(output_00001/{COMPLETE,data_00001.h5,info_00001.txt})
    marker=FDM_GROUP434_L9_HJM_Z95_MEASURED
fi
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 run.log comparison.json "${products[@]}" > artifacts.sha256
echo "$marker" > COMPLETE
