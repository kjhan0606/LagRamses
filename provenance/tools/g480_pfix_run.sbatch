#!/bin/bash
#SBATCH --job-name=rar-g480-pfix
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_pfix_run_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_pfix_run_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_pfix_run.sbatch")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 8589934592
out=$base/runs/g480_pfix_run_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch "$out/FAILED"' ERR
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE PYTHONOPTIMIZE=0
cp "$0" job.sbatch
echo "$rev" > revision.txt
tools=provenance/tools
ref=provenance/results
git -C "$repo" archive "$rev" "$tools"/{g480_pfix,g480_twelve,g480_thermal,g480_heat,g480_clock,lcdm_compare_start_density_floors}.py "$tools"/lcdm_g434_{stellar_start,stellar_history,metal_layout,metal_pair,density_floor_summary,startup_audit,adaptive_start,headers,phase_check,reader_check}.py "$ref"/{g480_twelve_1763185/zoom/{audit.json,effective.nml},g480_pfix_1763400/{binary.sha256,artifacts.sha256},g434_hllc_1762380/hllc/gate.nml,g480_thermal_1763124/{artifacts.sha256,inputs.sha256,zoom/audit.json},g480_hread_1762979/reader.json,g480_reaudit_1762967/artifacts.sha256,lcdm_g434_stellar_start_1752802/zoom/inputs.sha256} | tar -xf -
old=$base/runs/g480_thermal_1763124
ic=$base/initial_conditions/g480_reaudit_1762967
grep -Fxq G480_THERMAL_COMPLETE "$old/COMPLETE"
for name in artifacts.sha256 inputs.sha256; do cmp "$old/$name" "$ref/g480_thermal_1763124/$name"; done
(cd "$old"; sha256sum -c --status inputs.sha256 artifacts.sha256 parents.sha256)
(cd "$ic"; sha256sum -c --status "$old/zoom/selected_inputs.sha256")
sha256sum "$old"/{inputs,artifacts,parents}.sha256 > parents.sha256
build=$base/builds/g480_pfix_1763400
cmp "$build/artifacts.sha256" "$ref/g480_pfix_1763400/artifacts.sha256"
(cd "$build"; grep -Fxq G480_PFIX_BUILT COMPLETE; sha256sum -c --status artifacts.sha256 binary.sha256 diagnostic.sha256)
sha256sum "$build"/{artifacts,binary}.sha256 >> parents.sha256
cp "$build/ramses_final3d" .
ln -s "$old/ssp" ssp
mkdir zoom
cd zoom
for l in 8 9 10 11; do ln -s "$old/zoom/ic$l" "ic$l"; done
cp "$old"/zoom/{ssp,scalars,selected_inputs}.sha256 .
sed -i '/  ..\/ramses_final3d$/d' ssp.sha256
sed 's|  ramses_final3d$|  ../ramses_final3d|' "$build/binary.sha256" >> ssp.sha256
test "$(wc -l < ssp.sha256)" = 5
sha256sum -c --status scalars.sha256 ssp.sha256
py=/home/kjhan/miniconda3/bin/python
script=$out/$tools/g480_twelve.py
env -u LD_LIBRARY_PATH "$py" -Bs "$script" prepare "$old/zoom"
cmp effective.nml <(sed 's/^  nstepmax=2$/  nstepmax=12/' "$old/zoom/effective.nml")
cmp effective.nml "$out/$ref/g480_twelve_1763185/zoom/effective.nml"
mkdir ../replay
mv audit.json clock.json ledger.csv summary.json ../replay/
echo "Twelve coarse updates from z99. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dump and backup bytes. Budget 256 MiB free_bytes=$free $PWD/effective.nml" > ../storage.txt
cat ../storage.txt effective.nml
cd "$out"
sha256sum revision.txt job.sbatch parents.sha256 storage.txt replay/* zoom/{effective.nml,selected_inputs.sha256,ssp.sha256,scalars.sha256} > inputs.sha256
test "$SLURM_NTASKS" -eq 8
test "$SLURM_MEM_PER_NODE" -ge 196608
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for key in ${!RAR_@};do unset "$key";done
export RAR_PRESSURE_RECEIPT=1 RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
export RAR_IC_DENSITY_DIAGNOSTICS=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
cd zoom
srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml </dev/null > run.log 2>&1
if compgen -G 'output_*' || compgen -G 'backup_*' || compgen -G '*.h5'; then touch ../FAILED; exit 1; fi
sha256sum -c --status scalars.sha256 ssp.sha256
env -u LD_LIBRARY_PATH "$py" -Bs "$script" verify
env -u LD_LIBRARY_PATH "$py" -Bs "$out/$tools/g480_pfix.py"
cd "$out"
sha256sum -c --status inputs.sha256 parents.sha256
sha256sum inputs.sha256 zoom/{audit.json,clock.json,ledger.csv,summary.json,pressure.csv,pressure_summary.csv,run.log} > artifacts.sha256
echo G480_PFIX_RUN_COMPLETE > COMPLETE
