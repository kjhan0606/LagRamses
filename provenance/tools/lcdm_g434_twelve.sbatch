#!/bin/bash
#SBATCH --job-name=rar-g434-twelve
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=08:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_twelve_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_twelve_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/runs/lcdm_g434_twelve_from_1752802
parent=$base/runs/lcdm_g434_stellar_start_1752802/zoom
ic=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/lcdm_g434_twelve.sbatch")
cd "$root"
mkdir execution
trap 'if [[ ! -f "$root/COMPLETE" ]]; then touch "$root/REVIEW_REQUIRED"; fi' EXIT
test ! -e zoom/run.log
cp "$0" job.sbatch
echo "$1 $SLURM_JOB_ID" > revision.txt
git -C "$repo" archive "$1" 'provenance/tools/*.py' |tar -x
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 8589934592
cd zoom
echo "61142bc4821be137d29a1e54bba9ecea2af285c4efa1692c5f5b37053549e7f9  $parent/artifacts.sha256" |sha256sum -c --status
(cd "$parent";sha256sum -c --status artifacts.sha256;grep -Fxq G434_STELLAR_THREE_COMPLETE ../COMPLETE)
echo "004668fafbd945f64942b107e63ca91b5e9cb56e2648fe25b24db71bddfab386  effective.nml"|sha256sum -c --status
cmp effective.nml <(sed 's/^  nstepmax=3$/  nstepmax=12/' "$parent/effective.nml")
grep -E '  (ic|../ssp/|../ramses_final3d|reference.json|selected_inputs.sha256)' "$parent/inputs.sha256" > matched.sha256
sha256sum -c --status matched.sha256
(cd "$ic";sha256sum -c --status "$root/zoom/selected_inputs.sha256")
for file in ic*/ic_*; do
    if [[ -L "$file" ]]; then
        test "$file" -ef "$parent/$file"
        grep -Fq "  $(realpath --relative-to="$ic" "$file")" selected_inputs.sha256
    fi
done
printf 'Short LCDM z99 L8-12 hydro test capped at L13, 12 coarse steps\nnoutput=1 aout=1.1 tout=1d100 foutput=fbackup=1000000000\nzero snapshots and backups, free_bytes=%s\n%s/effective.nml\n' "$free" "$PWD" > ../output_policy.txt
sha256sum effective.nml matched.sha256 ../revision.txt ../job.sbatch ../output_policy.txt > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
export RAR_IC_DENSITY_DIAGNOSTICS=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1
test -z "$(find . -type d \( -name 'output_*' -o -name 'backup_*' \))"
sha256sum -c --status inputs.sha256
sha256sum -c --status matched.sha256
sha256sum inputs.sha256 run.log > raw.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -EB - "$root/provenance/tools" "$parent" <<'PY'
import json, sys
from pathlib import Path
sys.path.insert(0,sys.argv[1])
from lcdm_g434_stellar_history import history, thermal_difference
prior=json.loads((Path(sys.argv[2])/"audit.json").read_text())
report=history(Path("run.log").read_text(),json.loads(Path("reference.json").read_text()),12)
report["thermal_prefix_difference"]=thermal_difference(report["thermal"]["calls"][:48],prior["thermal"]["calls"])
if list(map(list,report["main"][:3]))!=prior["main"]:
    raise ValueError("Changed first three coarse steps")
Path("audit.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
PY
sha256sum raw.sha256 audit.json > artifacts.sha256
echo G434_TWELVE_COMPLETE > ../COMPLETE
