#!/bin/bash
#SBATCH --job-name=rar-g480-evo12
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=384G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_evolve12_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_evolve12_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_evolve12.sbatch")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 8589934592
out=$base/runs/g480_evolve12_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch "$out/FAILED"' ERR
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE PYTHONOPTIMIZE=0
cp "$0" job.sbatch
echo "$rev" > revision.txt
tools=provenance/tools
ref=provenance/results
git -C "$repo" archive "$rev" "$tools"/{g480_pfix,g480_evolve12,g480_hot12,g480_pressure_by_step,g480_thermal,g480_heat,g480_clock,lcdm_compare_start_density_floors}.py "$tools"/lcdm_g434_{stellar_start,stellar_history,metal_layout,metal_pair,density_floor_summary,startup_audit,adaptive_start,headers,phase_check,reader_check}.py "$ref"/{g480_hot12_1763470/{effective.nml,plan.json},lcdm_g434_stellar_start_1752802/clock/header.bin,g434_hllc_1762380/hllc/two_step/{run.log.gz,audit.json},g480_pfix_1763400/{binary.sha256,artifacts.sha256},g434_hllc_1762380/hllc/gate.nml,g480_thermal_1763124/{artifacts.sha256,inputs.sha256,zoom/audit.json},g480_hread_1762979/reader.json,g480_reaudit_1762967/artifacts.sha256,lcdm_g434_stellar_start_1752802/zoom/inputs.sha256} | tar -xf -
sha256sum "$ref"/g480_hot12_1763470/{effective.nml,plan.json} > parents.sha256
build=$base/builds/g480_pfix_1763400
cmp "$build/artifacts.sha256" "$ref/g480_pfix_1763400/artifacts.sha256"
(cd "$build"; grep -Fxq G480_PFIX_BUILT COMPLETE; sha256sum -c --status artifacts.sha256 binary.sha256 diagnostic.sha256)
sha256sum "$build"/{artifacts,binary}.sha256 >> parents.sha256
cp "$build/ramses_final3d" .
ln -s "$base/runs/g480_thermal_1763124/ssp" ssp
mkdir zoom
cd zoom
cp "$out/$ref/g480_hot12_1763470/effective.nml" .
grep '  ../ssp/' "$out/$ref/lcdm_g434_stellar_start_1752802/zoom/inputs.sha256" > ssp.sha256
sed 's|  ramses_final3d$|  ../ramses_final3d|' "$build/binary.sha256" >> ssp.sha256
test "$(wc -l < ssp.sha256)" = 5
sha256sum -c --status ssp.sha256
py=/home/kjhan/miniconda3/bin/python
script=$out/$tools/g480_evolve12.py
if [[ $2 == test ]]; then
    srun -n1 env -u LD_LIBRARY_PATH "$py" -Bs "$script" test
    cd "$out"
    sha256sum revision.txt job.sbatch parents.sha256 zoom/{effective.nml,ssp.sha256,summary.json,steps.csv} > artifacts.sha256
    echo G480_EVOLVE12_TEST > COMPLETE
    exit 0
fi
[[ $2 =~ ^[0-9]+$ ]]
prior=$base/runs/g480_evolve12_$2
grep -Fxq G480_EVOLVE12_TEST "$prior/COMPLETE"
(cd "$prior"; sha256sum -c --status artifacts.sha256)
cmp ../revision.txt "$prior/revision.txt"
cmp ssp.sha256 "$prior/zoom/ssp.sha256"
cmp effective.nml "$prior/zoom/effective.nml"
stage=$base/analysis/g480_hot12_1763476
ic=$base/initial_conditions/g480_fluid12_1763079
grep -Fxq G480_HOT12_STAGE "$stage/COMPLETE"
grep -Fxq 67652fa964e66ac491e96177a352a7a122c14d65 "$stage/revision.txt"
(cd "$stage"; sha256sum -c --status artifacts.sha256 parents.sha256)
cmp effective.nml "$stage/effective.nml"
cmp "$stage/plan.json" "$out/$ref/g480_hot12_1763470/plan.json"
cp "$stage"/{scalars.sha256,selected_inputs.sha256,reader.json} .
(cd "$ic"; sha256sum -c --status "$out/zoom/selected_inputs.sha256")
for l in 8 9 10 11 12; do ln -s "$stage/ic$l" "ic$l"; done
sha256sum -c --status scalars.sha256
sha256sum "$stage/artifacts.sha256" "$prior/artifacts.sha256" >> ../parents.sha256
echo "Group 480 z99 two coarse steps. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dump and backup bytes. Budget 256 MiB free_bytes=$free $PWD/effective.nml" > ../storage.txt
cat ../storage.txt effective.nml
cd "$out"
sha256sum revision.txt job.sbatch parents.sha256 storage.txt zoom/{effective.nml,ssp.sha256,scalars.sha256,selected_inputs.sha256,reader.json} > inputs.sha256
test "$SLURM_NTASKS" -eq 8
test "$SLURM_MEM_PER_NODE" -ge 393216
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
env -u LD_LIBRARY_PATH "$py" -Bs "$script" run
cd "$out"
sha256sum -c --status inputs.sha256 parents.sha256
sha256sum inputs.sha256 zoom/{audit.json,clock.json,ledger.csv,summary.json,pressure.csv,pressure_summary.csv,steps.csv,run.log} > artifacts.sha256
echo G480_EVOLVE12_COMPLETE > COMPLETE
