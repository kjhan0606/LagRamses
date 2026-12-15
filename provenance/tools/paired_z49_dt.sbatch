#!/bin/bash
#SBATCH --job-name=rar-paired-dt
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_dt_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_dt_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_z49_dt.sbatch")
root=$base/runs/paired_z49_dt_from_1757472
old=$base/runs/paired_step_1757472
parent=$base/analysis/qumond_parent_spectra_1757442
cd "$root"
check() {
    echo '1d5fefe35354b910ddc3598483e198bd46eeb595d6b1e5d2e2aa04b8780bccc0  stage.sha256' |sha256sum -c --status
    sha256sum --quiet -c stage.sha256
    (cd "$old";echo '705b422d4fbdfe3036c563457324016d63d7d04648c0aa26688c960559ea8989  inputs.sha256'|sha256sum --status -c;sha256sum --quiet -c inputs.sha256)
    (cd "$parent";sha256sum --quiet -c "$root/paired_inputs.sha256")
}
check
grep -Fxq 67c3cac97d024e19be6890856927168684a5ae98 revision.txt
for branch in lcdm half newtonian qumond;do
    ic=qumond
    if [[ $branch == lcdm || $branch == half ]]; then ic=lcdm;fi
    for level in ic4 ic5;do
        test "$(realpath -e "$branch/$level")" = "$parent/paired/$ic/$level"
    done
    test -z "$(find "$branch/run" -mindepth 1 ! -name effective.nml -print -quit)"
done
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 268435456
mkdir execution
trap 'if [[ ! -f COMPLETE ]]; then touch REVIEW_REQUIRED;fi' EXIT
cp "$0" job.sbatch
echo "job=$SLURM_JOB_ID runner=$rev free_bytes=$free" > launch.txt
sha256sum stage.sha256 job.sbatch launch.txt > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
tools=$old/source/provenance/tools
exe=$root/ramses_final3d
for key in ${!RAR_@};do unset "$key";done
export RAR_GLOBAL_INVENTORY=1 RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
# Keep independent controls even if one timestep fails a physical check.
for branch in lcdm half newtonian qumond;do
    check
    if [[ $branch == newtonian || $branch == qumond ]];then
        export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
        export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_GRAVITY_KICKS=1 RAR_QUMOND_EVOLVE_DT=0.02
    fi
    (cd "$branch/run" && srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml > run.log 2>&1)
    test -z "$(find "$branch/run" \( -name '*.h5' -o -name 'output_*' -o -name 'backup_*' \) -print -quit)"
    grep -Fq 'Run completed' "$branch/run/run.log"
    if grep -Eiq 'failed to converge|FATAL:|ERROR:|NaN/Inf detected' "$branch/run/run.log"; then exit 1; fi
done
check
sha256sum inputs.sha256 */run/run.log */run/*.tsv > raw.sha256
if grep -F '*** DIAG' */run/run.log; then exit 1; fi
for level in 4 5;do
    f=paired_force_$level.tsv
    cmp "$old/lcdm/run/$f" "lcdm/run/$f"
    cmp "half/run/$f" "lcdm/run/$f"
done
env -u LD_LIBRARY_PATH PYTHONPATH="$old/source/tests:$tools" /home/kjhan/miniconda3/bin/python -B - <<'AUDIT' > summary.json 2> check.log
from pathlib import Path
import json
from paired_first_step import log_check, summarize, verify
text=Path("half/run/run.log").read_text()
log_check(text,"lcdm")
half=verify(text,Path("half"),"lcdm")
stats=summarize(Path.cwd())
stats["lcdm_half"]=half
end=lambda r:r["records"][1]["a"]
assert half["records"][0]["a"]<end(half)<end(stats["lcdm"])
print(json.dumps(stats,allow_nan=False,indent=2))
AUDIT
sha256sum -c --status raw.sha256 inputs.sha256
sha256sum raw.sha256 check.log summary.json > artifacts.sha256
echo PAIRED_DT_VERIFIED > COMPLETE
