#!/bin/bash
#SBATCH --job-name=rar-wind-cool
#SBATCH --partition=normal
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_wind_cooling_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_wind_cooling_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_wind_cooling.sbatch")
build=$base/builds/peak_morton_1791791
prior=$base/runs/peak_qmpi_1791797
root=$base/runs/peak_wind_cooling_$SLURM_JOB_ID
cd "$root"
test "$SLURM_NTASKS" = 4
grep -Fxq "$SLURM_JOB_ID $rev" AUDITED
mkdir claimed
trap 'echo "Failure on line $LINENO" >"$root/FAILED"' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum --strict --status -c staged.sha256
(cd "$build"
 cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_qmpi_build_1791791/build.sha256")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 objects.sha256
 for f in cuRamses/cooling_fine.kjhan.f90 cuRamses/cooling_module.f90 lagRamses/amr_index.h;do
     cmp source/patch/$f <(git -C "$repo" show "$(cat revision.txt):patch/$f")
 done)
(cd "$prior"
 cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_qmpi_1791797/artifacts.sha256")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
git -C "$repo" show "$rev:provenance/tools/peak_wind_cooling.py" >replay.py
git -C "$repo" show "$rev:provenance/tools/peak_wind_cooling.f90" >probe.f90
git -C "$repo" show "$rev:provenance/results/peak_qmpi_check_1791798/precision.json" >precision.json
git -C "$repo" show "$rev:provenance/results/peak_wind_inventory_1791805/grid.csv" >grid.csv
ln -s "$prior"/{ic3,ic4,ic5,ssp} .
sed -e 's/^ noutput=2$/ noutput=1/' -e 's/^ aout=.*/ aout=1.1/' -e 's/^ tout=.*/ tout=1.0d100/' -e 's/^ foutput=.*/ foutput=1000000000/' "$prior/continuous.nml" |cmp - run/effective.nml
cp run/effective.nml effective.nml
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 2147483648
echo "z49 controlled cooling replay $root/run/effective.nml 200 steps noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No snapshots or backups. Budget 2 GiB free=$free." >policy.txt
dt=0.0025
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_EVOLVE_DT=$dt
export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1 RAR_QUMOND_FFT_PRECOND=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1
export RAR_QUMOND_SEQUENTIAL_SEED=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_RETURN_AUDIT_FROM=190 RAR_STELLAR_LOWZ_TABLE_FLOOR=1 RAR_SINK_SITE_LEDGER=1
unset PYTHONPATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB replay.py prepare "$prior" "$build"
sha256sum "$build"/{artifacts.sha256,objects.sha256} "$prior"/{inputs.sha256,logs.sha256} ic*/* ssp/* *.f90 replay.py precision.json targets.txt targets.bin ramses_final3d run/effective.nml >inputs.sha256
(
 cd run
 srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log \
     ../ramses_final3d effective.nml </dev/null >launcher.log 2>&1
 bash "$prior/cooling.sh" . 4
 for marker in 'Run completed' RAR_EARLY_GAS_REFINE RAR_QUMOND_FFT_PRECOND_V1 RAR_QUMOND_EVOLVE_END_V1;do grep -Fq "$marker" rank_0.log;done
 if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|godunov\+sync lev=' rank_*.log;then exit 1;fi
 shopt -s nullglob
 dumps=(output_* backup_*)
 test "${#dumps[@]}" = 0
 for i in 0 1 2 3;do
   cmp <(grep -E 'RAR_RETURN_(SSP|ROW)_V1|RAR_GLOBAL_INVENTORY_V1' rank_$i.log || true) \
       <(grep -E 'RAR_RETURN_(SSP|ROW)_V1|RAR_GLOBAL_INVENTORY_V1' "$prior/continuous/rank_$i.log" || true)
 done
)
"$py" -IsB replay.py check >summary.json
sha256sum --strict --status -c inputs.sha256 staged.sha256
sha256sum run/rank_*.log run/launcher.log >logs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 logs.sha256 commands.txt staged.sha256 AUDITED effective.nml replay.py probe.f90 targets.txt grid.csv cool.csv mixtures.csv summary.json >artifacts.sha256
echo WIND_COOLING_MEASURED >COMPLETE
