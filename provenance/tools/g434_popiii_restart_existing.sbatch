#!/bin/bash
#SBATCH --job-name=rar-popiii-restart-replay
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_restart_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_restart_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
source=$base/runs/g434_popiii_restart_control_1766951
revision=${1:?Pass committed revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_popiii_restart_existing.sbatch")
(cd "$source"; sha256sum --strict --status -c inputs.sha256)
grep -Fq 'Run completed' "$source/continuous/run.log"
grep -Fq RAR_POPIII_V1 "$source/continuous/run.log"
checkpoint=$source/continuous/output_00001/data_00001.h5
test -s "$checkpoint"
test "$(stat -c %s "$checkpoint")" -lt 536870912
out=$base/runs/g434_popiii_restart_replay_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
cp "$source/ramses_final3d" .
ln -s "$source/ssp" ssp
mkdir resume
cp "$source/resume/effective.nml" resume/effective.nml
mkdir resume/output_00001
ln -s "$checkpoint" resume/output_00001/data_00001.h5
printf '%s\n' "$revision" > revision.txt
printf 'Read the one existing 1766951 checkpoint and perform one single-rank resume. No new full snapshots or backups; noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. effective_namelist=%s/resume/effective.nml\n' "$out" > output_policy.txt
/home/kjhan/miniconda3/bin/python - "$checkpoint" <<'PY' > checkpoint.json
import sys,h5py,json,numpy as np
from pathlib import Path
p=Path(sys.argv[1])
with h5py.File(p) as f:
 h=f['header'].attrs; part=f['particles']
 typ=np.asarray(part['ptypep']);z=np.asarray(part['metallicity']);age=np.asarray(part['indtab']);birth=np.asarray(part['mp0'])
 mask=(typ==1)&(z==0)&(birth>0)&(age>0)
 if not np.any(mask): raise ValueError('Checkpoint has no progressed primordial stars')
 print(json.dumps({'bytes':p.stat().st_size,'step':int(np.asarray(h['nstep_coarse']).item()),'aexp':float(np.asarray(h['aexp']).item()),'progressed_primordial_stars':int(mask.sum())},indent=2))
PY
sha256sum job.sbatch revision.txt ramses_final3d resume/effective.nml output_policy.txt checkpoint.json "$checkpoint" "$source/inputs.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_SINK_TREE_APPEND_REBUILD=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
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
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 resume/run.log resume/srun.status > artifacts.sha256
printf '%s\n' ADAPTIVE_BIRTH_RESTART_REJECTED_WITH_ZERO_EXIT > COMPLETE
