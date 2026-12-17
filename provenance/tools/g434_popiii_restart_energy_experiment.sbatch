#!/bin/bash
#SBATCH --job-name=rar-p3-restart-fixture
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_restart_energy_experiment_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_popiii_restart_energy_experiment_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass full committed revision}
build_id=${2:?Pass energy-test build job ID}
[[ $build_id =~ ^[0-9]+$ ]]
build=$base/builds/g434_popiii_restart_energy_$build_id
donor=$base/runs/g434_popiii_steps_1752410
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_popiii_restart_energy_experiment.sbatch")
(cd "$build"; grep -Fxq RAR_POPIII_RESTART_ENERGY_FIXTURE_BUILD_ONLY COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$donor"; echo '154c6256b9ed3062ca71617510d95cfcb5c6c8e3498fa425b5c17b05f542d0d7  inputs.sha256' | sha256sum --strict --status -c; sha256sum --strict --status -c inputs.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
root=$base/runs/g434_popiii_restart_energy_experiment_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
cp "$build/ramses_final3d" .
cp -r "$donor"/{ic3,ic4,ssp} .
cp "$donor/allow/effective.nml" parent.nml
git -C "$repo" show "$revision:provenance/tools/lcdm_g434_seed_pair.py" > prepare.py
git -C "$repo" show "$revision:provenance/tools/g434_popiii_restart_compare.py" > compare.py
python3 -EB prepare.py > effective_paths.txt
mkdir continuous resume
cp off/ic_sink continuous/
python3 - <<'PY'
from pathlib import Path
s=Path('off/effective.nml').read_text()
def change(s,a,b):
 if s.count(a)!=1:raise ValueError(a)
 return s.replace(a,b)
s=change(s," outformat='hdf5'", " informat='hdf5'\n match_aout=.false.\n outformat='hdf5'")
s=change(s,' noutput=1',' noutput=3')
s=change(s,' aout=1.1',' aout=0.0271,0.0301,1.1')
s=change(s,' tout=1.0d100',' tout=1.0d100,1.0d100,1.0d100')
Path('continuous/effective.nml').write_text(s)
Path('resume/effective.nml').write_text(change(s,' nrestart=0',' nrestart=1'))
assert s.replace(' nrestart=0',' nrestart=1')==Path('resume/effective.nml').read_text()
PY
printf '%s\n' "$revision" > revision.txt
printf '%s\n' 'TEST ONLY, single-rank Newtonian z=49 four-step fixture; output a=0.0271,0.0301,1.1, tout=3*1e100, foutput=fbackup=1e9. Two reference outputs and one resumed output, approx 133 MB plus copied input checkpoint 44 MB; cap 512 MiB. Not a production or QUMOND run.' > output_policy.txt
printf 'continuous_namelist=%s/continuous/effective.nml\nresume_namelist=%s/resume/effective.nml\nfree_bytes=%s\n' "$root" "$root" "$free" >> output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt ramses_final3d parent.nml output_policy.txt prepare.py compare.py ssp/* ic*/ic_* continuous/effective.nml continuous/ic_sink resume/effective.nml > inputs.sha256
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
! grep -Eiq 'failed to converge|ERROR:|FATAL:|NaN/Inf detected|Too many iterations in solve_cooling' continuous/run.log
test -f continuous/output_00001/data_00001.h5 && test -f continuous/output_00002/data_00002.h5
mkdir resume/output_00001
cp continuous/output_00001/data_00001.h5 resume/output_00001/
chmod 400 resume/output_00001/data_00001.h5
sha256sum continuous/output_00001/data_00001.h5 resume/output_00001/data_00001.h5 > checkpoint.sha256
status=0
(cd resume; srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1) || status=$?
printf '%s\n' "$status" > resume/srun.status
test "$status" = 0
grep -Fq RAR_POPIII_RESTART_TEST_ONLY resume/run.log
grep -Fq RAR_RESTART_ENERGY_TEST_ONLY resume/run.log
grep -Fq 'Run completed' resume/run.log
grep -Fq RAR_POPIII_V1 resume/run.log
! grep -Eiq 'failed to converge|ERROR:|FATAL:|NaN/Inf detected|Too many iterations in solve_cooling' resume/run.log
test -f resume/output_00002/data_00002.h5
test -z "$(find . -type d -name 'backup_*' -print -quit)"
test "$(find continuous resume -type f -name 'data_*.h5' | wc -l)" = 4
test "$(du -sb continuous/output_* resume/output_* | awk '{s+=$1} END {print s}')" -lt 536870912
/home/kjhan/miniconda3/bin/python -EB compare.py continuous/output_00002/data_00002.h5 resume/output_00002/data_00002.h5 > comparison.json
sha256sum --strict --status -c inputs.sha256 checkpoint.sha256
sha256sum inputs.sha256 checkpoint.sha256 comparison.json continuous/run.log resume/run.log resume/srun.status > artifacts.sha256
printf '%s\n' 'RAR_POPIII_RESTART_ENERGY_EXPERIMENT_RECORDED_NOT_A_PASS' > COMPLETE
