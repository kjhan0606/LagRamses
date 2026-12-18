#!/bin/bash
#SBATCH --job-name=rar-dual-restart
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_dual_restart_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_dual_restart_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_dual_restart.sbatch")
root=$base/runs/peak_dual_restart_$SLURM_JOB_ID
build=$base/builds/peak_dual_birth_${2:-1776473}
if [[ $# == 2 ]];then
    grep -Fxq QUMOND_CHEB8=1 "$build/build_options.txt"
    baseline=$base/runs/peak_dual_restart_1776522
    (cd "$baseline";grep -Fxq DUAL_BIRTH_RESTART_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 full.sha256 inputs.sha256)
fi
prior=$base/runs/rar_hilbert_restore_1763964
cd "$root"
mkdir claimed
test "$rev" = "$(cat revision.txt)"
cp "$0" job.sbatch
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 2147483648
(cd "$build";grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$prior";grep -Fxq HILBERT_STREAMING_CHECKPOINT_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
for mode in continuous resume;do
    sed '/^ ivar_refine=0$/a\ rar_composite_birth=.true.\n rar_birth_level=5\n rar_birth_cut=0.5' "$prior/$mode/effective.nml" | cmp - "$mode/effective.nml"
done
echo "Live source restart. $root/{continuous,resume}/effective.nml noutput=1 aout=1.1 tout=1e100 fbackup=1e9 foutput=4,8 respectively, 3 dumps at steps 4,8,8 about 52 MiB each. Budget 2 GiB, free=$free." > policy.txt
cp "$build/source/bin/ramses_final3d" .
ln -s "$prior/ssp" .
git -C "$repo" show "$rev:provenance/tools/lcdm_g434_metal_layout.py" > layout.py
git -C "$repo" show "$rev:provenance/tools/peak_dual_restart.py" > audit.py
py=/home/kjhan/miniconda3/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
for lev in 3 4 5;do
    mkdir ic"$lev"
    ln -s "$prior/ic$lev"/ic_* ic"$lev"/
done
"$py" -sB - <<'PY'
from pathlib import Path
from layout import uniform_files
for lev in (3,4,5):
    path=Path(f'ic{lev}')
    uniform_files(path,{14:float(lev==5)})
    uniform_files(path,{13:lev/128,14:float(lev==5)},check=True)
PY
sha256sum job.sbatch revision.txt policy.txt *.py */effective.nml ic*/* ssp/* ramses_final3d "$build/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_EVOLVE_DT=0.05
export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1 RAR_QUMOND_FFT_PRECOND=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1
for mode in continuous resume;do
    (
    cd "$mode"
    if [[ $mode == resume ]];then
        ln -s ../continuous/output_00001 .
        export RAR_HDF5_PRESERVE_HILBERT=1
    fi
    srun --mpi=pmi2 --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log ../ramses_final3d effective.nml > launcher.log 2>&1
    grep -Fq 'Run completed' rank_0.log
    if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge' rank_*.log;then exit 1;fi
    test -f output_00002/COMPLETE
    test -f output_00001/COMPLETE
    test "$(find . -maxdepth 1 -type d -name 'backup_*'|wc -l)" = 0
    test "$(find . -maxdepth 1 -type d -name 'output_*'|wc -l)" = "$([[ $mode == continuous ]] && echo 2 || echo 1)"
    )
done
env -u LD_LIBRARY_PATH "$py" -IsB audit.py > summary.json
extra=()
if [[ $# == 2 ]];then
    cmp continuous/effective.nml "$baseline/continuous/effective.nml"
    cmp <(grep -E '  (ic[0-9]/|ssp/)' inputs.sha256) <(grep -E '  (ic[0-9]/|ssp/)' "$baseline/inputs.sha256")
    sha256sum "$baseline"/{artifacts.sha256,full.sha256,continuous/output_00002/data_00002.h5} > baseline.sha256
    env -u LD_LIBRARY_PATH "$py" -IsB audit.py "$baseline/continuous" > comparison.json
    extra=(comparison.json baseline.sha256)
fi
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 2147483648
sha256sum continuous/output_*/data*.h5 resume/output_00002/data*.h5 */rank_*.log > full.sha256
sha256sum inputs.sha256 full.sha256 revision.txt policy.txt job.sbatch */effective.nml summary.json "${extra[@]}" > artifacts.sha256
echo DUAL_BIRTH_RESTART_VERIFIED > COMPLETE
