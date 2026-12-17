#!/bin/bash
#SBATCH --job-name=rar-popiii-restart-control
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_restart_control_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_restart_control_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build_id=${2:?Pass verified Pop III build job ID}
[[ $build_id =~ ^[0-9]+$ ]]
build=$base/builds/g434_sink_popiii_$build_id
donor=$base/runs/g434_popiii_steps_1752410
revision=${1:?Pass committed revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_popiii_restart_control.sbatch")
(cd "$build"; grep -Fxq SINK_POPIII_BUILD_AND_UNIT_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
(cd "$donor"; echo '154c6256b9ed3062ca71617510d95cfcb5c6c8e3498fa425b5c17b05f542d0d7  inputs.sha256' | sha256sum --strict --status -c; sha256sum --strict --status -c inputs.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
root=$base/runs/g434_popiii_restart_control_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
cp "$build/ramses_final3d" .
cp -r "$donor"/{ic3,ic4,ssp} .
cp "$donor/allow/effective.nml" parent.nml
git -C "$repo" show "$revision:provenance/tools/lcdm_g434_seed_pair.py" > prepare.py
python3 -EB prepare.py > effective_paths.txt
mkdir continuous resume
cp off/ic_sink continuous/
cp off/effective.nml continuous/effective.nml
python3 - <<'PY'
from pathlib import Path
src=Path('off/effective.nml').read_text()
def once(s,a,b):
 if s.count(a)!=1: raise ValueError('Unexpected deck: '+a)
 return s.replace(a,b)
base=once(src," outformat='hdf5'", " informat='hdf5'\n match_aout=.false.\n outformat='hdf5'")
cont=once(base,' noutput=1',' noutput=2')
cont=once(cont,' aout=1.1',' aout=0.0271,1.1')
cont=once(cont,' tout=1.0d100',' tout=1.0d100,1.0d100')
resume=once(base,' nrestart=0',' nrestart=1')
Path('continuous/effective.nml').write_text(cont)
Path('resume/effective.nml').write_text(resume)
PY
printf '%s\n' "$revision" > revision.txt
printf 'Single-rank primordial CDM+gas restart control; nstepmax=4. Continuous noutput=2 aout=0.0271,1.1 tout=2*1e100. Expected one small HDF5 checkpoint at a~0.0271; reserve 512 MiB, existing analogous checkpoint 51 MiB. Resume noutput=1 aout=1.1 tout=1e100; no new snapshots. Both foutput=fbackup=1e9; no backups. Existing checkpoint is preserved. Free bytes %s.\n' "$free" > output_policy.txt
printf 'continuous_namelist=%s/continuous/effective.nml\nresume_namelist=%s/resume/effective.nml\n' "$root" "$root" >> output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt ramses_final3d parent.nml output_policy.txt prepare.py ssp/* ic*/ic_* continuous/effective.nml continuous/ic_sink resume/effective.nml > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_SINK_TREE_APPEND_REBUILD=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
(cd continuous; srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1)
grep -Fq 'Run completed' continuous/run.log
grep -Fq RAR_POPIII_V1 continuous/run.log
test "$(find continuous -maxdepth 1 -type d -name 'output_*' -printf '%f\n')" = output_00001
test -f continuous/output_00001/data_00001.h5
test "$(stat -c %s continuous/output_00001/data_00001.h5)" -lt 536870912
test -z "$(find . -type d -name 'backup_*' -print -quit)"
/home/kjhan/miniconda3/bin/python - <<'PY' > checkpoint.json
from pathlib import Path
import h5py,json,numpy as np
p=Path('continuous/output_00001/data_00001.h5')
with h5py.File(p) as f:
 h=f['header'].attrs
 part=f['particles']
 typ=np.asarray(part['ptypep']); z=np.asarray(part['metallicity']); age=np.asarray(part['indtab']); birth=np.asarray(part['mp0'])
 mask=(typ==1)&(z==0)&(birth>0)&(age>0)
 if not np.any(mask): raise ValueError('Checkpoint contains no progressed primordial star')
 print(json.dumps({'bytes':p.stat().st_size,'step':int(h['nstep_coarse']),'aexp':float(h['aexp']),'progressed_primordial_stars':int(mask.sum())},indent=2))
PY
sha256sum continuous/output_00001/data_00001.h5 > checkpoint.sha256
mkdir resume/output_00001
ln -s ../../continuous/output_00001/data_00001.h5 resume/output_00001/data_00001.h5
status=0
(cd resume; srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1) || status=$?
printf '%s\n' "$status" > resume/srun.status
# Current adaptive-birth validation rejects nrestart before the Pop III
# source executes. The legacy clean_stop can nevertheless return status zero.
test "$status" = 0
grep -Fq 'ERROR: invalid RAR birth map, level, cut, physics or tracer layout' resume/run.log
grep -Fq 'Too many errors in the namelist' resume/run.log
if grep -Fq 'Phase 0 source evaluation failed:' resume/run.log; then exit 1; fi
test "$(find resume -maxdepth 1 -type d -name 'output_*' -printf '%f\n')" = output_00001
test -z "$(find . -type d -name 'backup_*' -print -quit)"
sha256sum --strict --status -c inputs.sha256 checkpoint.sha256
sha256sum inputs.sha256 checkpoint.sha256 checkpoint.json continuous/run.log resume/run.log resume/srun.status > artifacts.sha256
printf '%s\n' ADAPTIVE_BIRTH_RESTART_REJECTED_WITH_ZERO_EXIT > COMPLETE
