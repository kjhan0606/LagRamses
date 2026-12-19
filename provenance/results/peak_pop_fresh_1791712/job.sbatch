#!/bin/bash
#SBATCH --job-name=rar-q-pop-fresh
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_pop_fresh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_pop_fresh_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_pop_fresh.sbatch")
build=$base/builds/peak_morton_1791623
manifest=peak_qpp_pop_1791622/1791623_artifacts.sha256
steps=160
case ${2:-short} in
    short) ;;
    returns)
        build=$base/builds/peak_morton_1791685
        manifest=peak_energy_build_1791684/1791685_artifacts.sha256
        steps=200 ;;
    *) exit 2 ;;
esac
prior=$base/runs/peak_dual_restart_1776598
root=$base/runs/peak_pop_fresh_$SLURM_JOB_ID
cd "$root"
test "$SLURM_NTASKS" = 1
grep -Fxq "$SLURM_JOB_ID $rev" AUDITED
mkdir claimed
trap 'echo "Failure on line $LINENO" >"$root/FAILED"' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum --strict --status -c staged.sha256
git -C "$repo" show "$rev:provenance/tools/lcdm_g434_metal_layout.py" >layout.py
git -C "$repo" show "$rev:provenance/tools/peak_pop_fresh.py" >measure.py
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" >cooling.sh
git -C "$repo" show "$rev:provenance/results/peak_birth_release_1791564/early.nml" |
    sed -e "s/^ nstepmax=160$/ nstepmax=$steps/" -e "s/^ foutput=160$/ foutput=$steps/" >effective.nml
cmp effective.nml fresh/effective.nml
cmp "$prior/inputs.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_dual_restart_1776598/inputs.sha256")
(cd "$prior";grep -Fxq DUAL_BIRTH_RESTART_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256)
(cd "$build";grep -Fxq WIDE_BUILD_VERIFIED COMPLETE;grep -Fxq QUMOND_CHEB8=1 build_options.txt
 grep -Fxq RAR_POPIII=1 build_options.txt;grep -Fxq NVAR=19 build_options.txt
 cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/$manifest")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$build/source/bin/ramses_final3d" .
ln -s "$prior/ssp" .
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 4294967296
echo "z49 $root/fresh/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=$steps fbackup=1e9. One 64 MiB dump. Zero backups. Budget 2 GiB free=$free." >policy.txt
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
py=/home/kjhan/miniconda3/bin/python
export OPENBLAS_NUM_THREADS=1
"$py" -sB - "$prior" <<'PY'
from pathlib import Path
import sys
from layout import uniform_files
fractions={1:0.,2:.76,3:.24,6:0.}
for lev in [3,4,5]:
    d=Path(f"ic{lev}")
    d.mkdir()
    for src in (Path(sys.argv[1])/d).iterdir():
        if src.name.startswith("ic_") and src.name not in {f"ic_pvar_{i:05d}" for i in fractions}:
            (d/src.name).symlink_to(src)
    uniform_files(d,fractions)
    uniform_files(d,{**fractions,13:lev/128,14:float(lev==5)},check=True)
PY
sha256sum job.sbatch revision.txt policy.txt *.py *.sh *.nml fresh/effective.nml ic*/* ssp/* ramses_final3d "$build/artifacts.sha256" >inputs.sha256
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
# Single-rank initialization uses the finest occupied IC level (L5).
# Fix both widths to one L5 cell for this source test, including after refinement.
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
export RAR_STELLAR_BIRTH_LEDGER=1
export RAR_SINK_SITE_LEDGER=1
export RAR_STELLAR_COMMIT_LEDGER=1
(
    cd fresh
    srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log \
        ../ramses_final3d effective.nml </dev/null >launcher.log 2>&1
    bash ../cooling.sh . 1
    for marker in 'Run completed' RAR_EARLY_GAS_REFINE RAR_QUMOND_FFT_PRECOND_V1 RAR_QUMOND_EVOLVE_END_V1;do grep -Fq "$marker" rank_0.log;done
    if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|godunov\+sync lev=' rank_0.log;then exit 1;fi
    shopt -s nullglob
    dumps=(output_*) backups=(backup_*)
    test "${#backups[@]}" = 0;test "${#dumps[@]}" = 1
    grep -Fxq 00001 output_00001/COMPLETE
)
sha256sum --strict --status -c inputs.sha256
sha256sum fresh/rank_0.log fresh/launcher.log fresh/output_00001/{COMPLETE,data_00001.h5} >logs.sha256
env -u LD_LIBRARY_PATH "$py" -IsB measure.py "$steps" >summary.json
sha256sum job.sbatch *.sh *.py *.nml revision.txt AUDITED staged.sha256 policy.txt inputs.sha256 logs.sha256 summary.json >artifacts.sha256
echo QUMOND_PRIMORDIAL_MEASURED >COMPLETE
