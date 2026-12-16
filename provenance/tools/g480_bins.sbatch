#!/bin/bash
#SBATCH --job-name=rar-g480-bins
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_bins_run_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_bins_run_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_bins.sbatch")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 8589934592
width=${3:-2}
case "$width" in
    1) kind=control ;;
    2) kind=half ;;
    4) kind=quarter ;;
    8) kind=eighth ;;
    *) exit 2 ;;
esac
out=$base/runs/g480_bins_run_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch "$out/FAILED"' ERR
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE PYTHONOPTIMIZE=0
cp "$0" job.sbatch
echo "$rev" > revision.txt
tools=provenance/tools
ref=provenance/results
git -C "$repo" archive "$rev" "$tools"/{g480_bins,g480_region,g480_temp,g480_pfix,g480_half,g480_pressure_by_step,g480_hot12,g480_evolve12,g480_thermal,g480_heat,g480_clock,lcdm_compare_start_density_floors}.py "$tools"/lcdm_g434_{stellar_start,stellar_history,metal_layout,metal_pair,density_floor_summary,startup_audit,adaptive_start,headers,phase_check,reader_check}.py "$ref"/{g480_origin_run_1763567/zoom/effective.nml,g480_quarter_1763623/zoom/effective.nml,g480_half_1763537/zoom/effective.nml,g480_twelve_1763185/zoom/{audit.json,effective.nml,clock.json},g434_hllc_1762380/hllc/gate.nml,g480_thermal_1763124/{artifacts.sha256,inputs.sha256,zoom/audit.json},g480_hread_1762979/reader.json,g480_reaudit_1762967/artifacts.sha256,lcdm_g434_stellar_start_1752802/zoom/inputs.sha256} | tar -xf -
old=$base/runs/g480_thermal_1763124
ic=$base/initial_conditions/g480_reaudit_1762967
grep -Fxq G480_THERMAL_COMPLETE "$old/COMPLETE"
for name in artifacts.sha256 inputs.sha256; do cmp "$old/$name" "$ref/g480_thermal_1763124/$name"; done
(cd "$old"; sha256sum -c --status inputs.sha256 artifacts.sha256 parents.sha256)
(cd "$ic"; sha256sum -c --status "$old/zoom/selected_inputs.sha256")
sha256sum "$old"/{inputs,artifacts,parents}.sha256 > parents.sha256
build=$base/builds/g480_bins_1764379
grep -Fxq a1fa38cb8e4aa5815abf943f6783a1e33e3f4bda "$build/revision.txt"
cmp "$build/job.sbatch" <(git -C "$repo" show "$rev:provenance/tools/g480_bins_build.sbatch")
cmp "$build/region.inc" <(git -C "$repo" show "$rev:provenance/tools/g480_bins.inc")
cmp "$build/receipt.inc" <(git -C "$repo" show "$rev:provenance/tools/g480_pfix.inc")
(cd "$build"; grep -Fxq G480_BINS_BUILT COMPLETE; sha256sum -c --status artifacts.sha256 binary.sha256 diagnostic.sha256)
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
script=$out/$tools/g480_region.py
srun -n1 env -u LD_LIBRARY_PATH "$py" -Bs "$out/$tools/g480_bins.py" test
srun -n1 env -u LD_LIBRARY_PATH "$py" -Bs "$script" test "$width"
case "$width" in
    1) oldid=1763743 ;;
    2) oldid=1763746 ;;
    4) oldid=1763747 ;;
    8) oldid=1763848 ;;
esac
match=$base/runs/g480_region_run_$oldid
grep -Fxq "G480_REGION_${kind^^}_COMPLETE" "$match/COMPLETE"
cmp effective.nml "$match/zoom/effective.nml"
(cd "$match"; sha256sum -c --status artifacts.sha256 inputs.sha256)
sha256sum "$match"/{artifacts.sha256,zoom/region.csv} >> ../parents.sha256
echo "Group 480 z99 $((4*width)) coarse steps. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero dump and backup bytes. Budget 256 MiB free_bytes=$free $PWD/effective.nml" > ../storage.txt
cat ../storage.txt test.json effective.nml
cd "$out"
if [[ $2 == test ]]; then
    sha256sum revision.txt job.sbatch parents.sha256 storage.txt zoom/{effective.nml,test.json,ssp.sha256} > artifacts.sha256
    echo "G480_BINS_${kind^^}_TEST" > COMPLETE
    exit 0
fi
[[ $2 =~ ^[0-9]+$ ]]
prior=$base/runs/g480_bins_run_$2
grep -Fxq "G480_BINS_${kind^^}_TEST" "$prior/COMPLETE"
(cd "$prior"; sha256sum -c --status artifacts.sha256)
for x in revision.txt zoom/{effective.nml,test.json,ssp.sha256}; do cmp "$x" "$prior/$x"; done
control=$base/runs/g480_pfix_run_1763411
grep -Fxq G480_PFIX_RUN_COMPLETE "$control/COMPLETE"
grep -Fxq baaf19c459cc261ad4992258ea5f11fe0786bd19 "$control/revision.txt"
(cd "$control"; sha256sum -c --status inputs.sha256 artifacts.sha256)
cmp "$control/zoom/effective.nml" "$ref/g480_twelve_1763185/zoom/effective.nml"
cmp <(grep -F '  ../ssp/' "$control/zoom/ssp.sha256") <(grep -F '  ../ssp/' zoom/ssp.sha256)
case "$width" in
    1) replay=$control ;;
    2) replay=$base/runs/g480_half_1763541 ;;
    4|8) replay=$base/runs/g480_quarter_1763624 ;;
esac
grep -Eq '^G480_(PFIX_RUN|HALF|QUARTER)_COMPLETE$' "$replay/COMPLETE"
(cd "$replay"; sha256sum -c --status artifacts.sha256 inputs.sha256)
sha256sum "$replay/artifacts.sha256" >> parents.sha256
cp "$replay/zoom/audit.json" zoom/replay.json
head -c 56 zoom/ic8/ic_deltab > zoom/header.bin
cp "$control/zoom/pressure.csv" zoom/reference_pressure.csv
sha256sum "$prior/artifacts.sha256" "$control/artifacts.sha256" >> parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 storage.txt zoom/{effective.nml,test.json,replay.json,header.bin,reference_pressure.csv,selected_inputs.sha256,ssp.sha256,scalars.sha256} > inputs.sha256
test "$SLURM_NTASKS" -eq 8
test "$SLURM_MEM_PER_NODE" -ge 196608
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for key in ${!RAR_@};do unset "$key";done
export RAR_REGION_STATE=1 RAR_PRESSURE_RECEIPT=1 RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
export RAR_IC_DENSITY_DIAGNOSTICS=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
cd zoom
srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml </dev/null > run.log 2>&1
if compgen -G 'output_*' || compgen -G 'backup_*' || compgen -G '*.h5'; then touch ../FAILED; exit 1; fi
sha256sum -c --status scalars.sha256 ssp.sha256
env -u LD_LIBRARY_PATH "$py" -Bs "$script" run "$width"
env -u LD_LIBRARY_PATH "$py" -Bs "$out/$tools/g480_bins.py" "$match/zoom"
cd "$out"
sha256sum -c --status inputs.sha256 parents.sha256
sha256sum inputs.sha256 zoom/{audit.json,region.csv,bins.csv,levels.csv,tails.csv,clock.json,ledger.csv,epochs.csv,pressure.csv,pressure_summary.csv,run.log} > artifacts.sha256
echo "G480_BINS_${kind^^}_COMPLETE" > COMPLETE
