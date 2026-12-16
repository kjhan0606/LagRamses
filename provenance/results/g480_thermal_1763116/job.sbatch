#!/bin/bash
#SBATCH --job-name=rar-g480-thermal
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_thermal_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_thermal_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_thermal.sbatch")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 8589934592
out=$base/runs/g480_thermal_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch "$out/FAILED"' ERR
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE PYTHONOPTIMIZE=0
cp "$0" job.sbatch
echo "$rev" > revision.txt
tools=provenance/tools
ref=provenance/results
git -C "$repo" archive "$rev" "$tools"/{g480_thermal,lcdm_compare_start_density_floors}.py "$tools"/lcdm_g434_{stellar_start,stellar_history,metal_layout,metal_pair,density_floor_summary,startup_audit,adaptive_start,headers,phase_check,reader_check}.py "$ref"/{g434_hllc_1762380/hllc/gate.nml,g434_hllc_1762380/hllc/two_step/run.log.gz,g434_hllc_1762380/hllc/two_step/audit.json,g480_hread_1762979/reader.json,g480_reaudit_1762967/artifacts.sha256,lcdm_g434_stellar_start_1752802/zoom/inputs.sha256} | tar -xf -
build=$base/builds/g434_birth_1752438
(cd "$build"; grep -Fxq G434_BIRTH_BUILD_COMPLETE COMPLETE
echo 'bdb6f88afdd358878d67e090cb5e09571005614d61f7427c29f453d1f0615885  PAYLOAD.sha256' | sha256sum -c --status
sha256sum -c --status PAYLOAD.sha256 physics_sources.sha256)
cp "$build/ramses_final3d" .
ln -s "$base/runs/lcdm_g434_twelve_from_1752802/ssp" ssp
ic=$base/initial_conditions/g480_reaudit_1762967
cmp "$ic/artifacts.sha256" "$ref/g480_reaudit_1762967/artifacts.sha256"
(cd "$ic"; sha256sum -c --status inputs.sha256 artifacts.sha256)
sha256sum "$ic"/{inputs,artifacts}.sha256 "$build/PAYLOAD.sha256" > parents.sha256
mkdir zoom
cd zoom
grep -E '  (../ssp/|../ramses_final3d$)' "$out/$ref/lcdm_g434_stellar_start_1752802/zoom/inputs.sha256" > ssp.sha256
test "$(wc -l < ssp.sha256)" = 5
sha256sum -c --status ssp.sha256
grep '  ics/level_' "$ic/artifacts.sha256" > selected_inputs.sha256
py=/home/kjhan/miniconda3/bin/python
script=$out/$tools/g480_thermal.py
env -u LD_LIBRARY_PATH "$py" -Bs "$script" prepare "$ic"
echo "Two coarse updates from z99, no scheduled output reached. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dump and backup bytes. Budget 2 GiB free_bytes=$free $PWD/effective.nml" > ../storage.txt
cat ../storage.txt effective.nml
sha256sum ic*/ic_pvar_* > scalars.sha256
cd "$out"
sha256sum {revision.txt,job.sbatch,parents.sha256,storage.txt} zoom/{effective.nml,stage.json,selected_inputs.sha256,ssp.sha256,scalars.sha256} > inputs.sha256
if [[ $2 == test ]]; then
    sha256sum inputs.sha256 > artifacts.sha256
    echo G480_THERMAL_PREPARED > COMPLETE
    exit 0
fi
[[ $2 =~ ^[0-9]+$ ]]
prior=$base/runs/g480_thermal_$2
grep -Fxq G480_THERMAL_PREPARED "$prior/COMPLETE"
(cd "$prior"; sha256sum -c --status inputs.sha256 artifacts.sha256)
cmp "$prior/revision.txt" revision.txt
for name in effective.nml stage.json scalars.sha256; do cmp "$prior/zoom/$name" "zoom/$name"; done
test "$SLURM_NTASKS" -eq 8
test "$SLURM_MEM_PER_NODE" -ge 196608
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for key in ${!RAR_@};do unset "$key";done
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
export RAR_IC_DENSITY_DIAGNOSTICS=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
cd zoom
srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml </dev/null > run.log 2>&1
if compgen -G 'output_*' || compgen -G 'backup_*' || compgen -G '*.h5'; then touch ../FAILED; exit 1; fi
sha256sum -c --status scalars.sha256 ssp.sha256
env -u LD_LIBRARY_PATH "$py" -Bs "$script" verify
cd "$out"
sha256sum -c --status inputs.sha256 parents.sha256
sha256sum inputs.sha256 zoom/{audit.json,run.log} > artifacts.sha256
echo G480_THERMAL_COMPLETE > COMPLETE
