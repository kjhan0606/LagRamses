#!/bin/bash
#SBATCH --job-name=rar-g434-stars
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_stellar_start_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_stellar_start_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g434_birth_1752438
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/lcdm_g434_stellar_start.sbatch")
(
    cd "$build"
    grep -Fxq G434_BIRTH_BUILD_COMPLETE COMPLETE
    grep -Fxq source=56bc54a36985661b729756277967e01d8d52e9b9 revisions.txt
    grep -Fxq popiii=1 revisions.txt
    grep -Fxq adaptive=1 revisions.txt
    echo "$2  PAYLOAD.sha256" | sha256sum -c --status
    sha256sum -c --status PAYLOAD.sha256
    sha256sum -c --status physics_sources.sha256
)
steps=0
if [[ $# == 3 && $3 == --three ]]; then
    steps=3
    prior=$base/runs/lcdm_g434_stellar_start_1752536
    verified=$base/runs/g434_start_recheck_1752793
    (
        cd "$verified"
        echo '1ffea987a1e2f339dd05c7cba240d70aae758c089121be7abe60e6f6e2d6240c  artifacts.sha256'|sha256sum -c --status
        grep -Fxq G434_STELLAR_START_COMPLETE COMPLETE
        sha256sum -c --status artifacts.sha256
        cmp run.log "$prior/zoom/run.log"
        cmp effective.nml "$prior/zoom/effective.nml"
        cd "$prior/zoom"
        sha256sum -c --status inputs.sha256
        cmp inputs.sha256 <(git -C "$repo" show "$1:provenance/results/lcdm_g434_stellar_start_1752536/zoom/inputs.sha256")
    )
elif [[ $# != 2 ]]; then exit 2; fi
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 8589934592
root=$base/runs/lcdm_g434_stellar_start_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'if [[ ! -f "$root/COMPLETE" ]]; then touch "$root/FAILED"; fi' EXIT
cp "$0" job.sbatch
cp "$build"/{revisions.txt,ramses_final3d} .
grep '  ramses_final3d$' "$build/PAYLOAD.sha256"|sha256sum -c --status
printf 'pilot=%s\npayload=%s\n' "$1" "$2" >> revisions.txt
ic=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
test -f "$ic/COMPLETE"
git -C "$repo" archive "$1" 'provenance/tools/*.py' provenance/results/{g434_cool13_1752272/adaptive,g434_popiii_steps_1752410/allow/effective.nml,qumond_popiii_1752465/inputs.sha256} |tar -x
ref=$root/provenance/results
grep '  ssp/' "$ref/qumond_popiii_1752465/inputs.sha256" > ssp.sha256
cp -r "$base/runs/qumond_popiii_1752465/ssp" .
sha256sum -c --status ssp.sha256
mkdir zoom
cd zoom
cp "$ref/g434_cool13_1752272/adaptive/selected_inputs.sha256" .
echo '1da0fcbca1c362bd7c820d1eeea85b0025dc57a2065d5918da48fc1a56aa31f3  selected_inputs.sha256' |sha256sum -c --status
(cd "$ic";sha256sum -c --status "$root/zoom/selected_inputs.sha256")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
script=$root/provenance/tools/lcdm_g434_stellar_start.py
python=/home/kjhan/miniconda3/bin/python
"$python" -EB "$script" stage "$ic"
if ((steps)); then
    cmp effective.nml "$prior/zoom/effective.nml"
    cp "$verified/audit.json" reference.json
    "$python" -EB -c 'import json,sys
from pathlib import Path
sys.path.insert(0,sys.argv[1])
from lcdm_g434_stellar_history import history
print(json.dumps(history(Path(sys.argv[2]).read_text(),json.loads(Path("reference.json").read_text()),1),allow_nan=False))' \
        "$root/provenance/tools" "$prior/zoom/run.log" > startup_recheck.json
    sed -i 's/^  nstepmax=0$/  nstepmax=3/' effective.nml
    echo '3445ceb23da26b672cc0a33cf30c798f5a14e2dc4adb158986087caf673e29ab  effective.nml' |sha256sum -c --status
    echo recheck=1752793 >> ../revisions.txt
    echo reference=1752536 >> ../revisions.txt
else
    echo '14b4b74c21065d4e3e5c975f463d7b2aa60d2b445057fad99fce4f8f7eb34136  effective.nml' |sha256sum -c --status
fi
printf 'z99 L8-12 LCDM stellar startup L13 cap nstepmax=%s\nnoutput=1 aout=1.1 tout=1d100 foutput=fbackup=1000000000\nzero dumps and backups zero dump bytes free_bytes=%s\n%s/effective.nml\n' "$steps" "$free" "$PWD" | tee ../output_policy.txt
sha256sum effective.nml selected_inputs.sha256 ic*/ic_pvar_* ../ramses_final3d ../ssp/* ../revisions.txt ../output_policy.txt ../job.sbatch > inputs.sha256
if ((steps)); then
    sha256sum reference.json startup_recheck.json >> inputs.sha256
    cmp <(grep -E '  (ic|../ssp/|../ramses_final3d)' inputs.sha256) <(grep -E '  (ic|../ssp/|../ramses_final3d)' "$prior/zoom/inputs.sha256")
fi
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
if ((steps)); then
    env -u LD_LIBRARY_PATH "$python" -EB "$root/provenance/tools/lcdm_g434_stellar_history.py" reference.json
else
    env -u LD_LIBRARY_PATH "$python" -EB "$script" audit
fi
sha256sum inputs.sha256 run.log audit.json > artifacts.sha256
if ((steps)); then
    echo G434_STELLAR_THREE_COMPLETE > ../COMPLETE
else
    echo G434_STELLAR_START_COMPLETE > ../COMPLETE
fi
