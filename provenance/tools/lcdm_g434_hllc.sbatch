#!/bin/bash
#SBATCH --job-name=rar-g434-hllc
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=08:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_hllc_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_hllc_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
reference=$base/runs/lcdm_g434_twelve_from_1752802
trace=$base/analysis/g434_site_audit_1759142
ic=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/lcdm_g434_hllc.sbatch")
(cd "$trace"
 echo 'a454e01bcc77ffe252e42555489b9f690582dfb1551890b2fe01a793395742d7  artifacts.sha256'|sha256sum --status -c
 sha256sum --status -c artifacts.sha256
 test -s COMPLETE
 grep -Fq '"local": 6' flux.json)
(cd "$reference/zoom"
 echo '90f06a418a68d0fe4fd629e9f6605cb9d7123d3f16292c45c93286d8e2c62f4b  raw.sha256'|sha256sum --status -c
 sha256sum --status -c raw.sha256 inputs.sha256 matched.sha256
 grep -Eq '\*\*\* DIAG.*godunov\+sync lev= 8' run.log
 cd "$ic"
 sha256sum --status -c "$reference/zoom/selected_inputs.sha256")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 8589934592
out=$base/runs/lcdm_g434_hllc_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch REVIEW_REQUIRED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$reference"/ramses_final3d .
echo 'f9860ac22654e02362d6576e3b26dbb7c20fe635bf2ec5736d6fb91870432652  ramses_final3d'|sha256sum --status -c
ln -s "$reference/ssp" ssp
git -C "$repo" archive "$rev" -- 'provenance/tools/*.py' |tar xf -
sha256sum "$reference/zoom"/{raw,matched,inputs,selected_inputs}.sha256 "$trace/artifacts.sha256" > parents.sha256
for path in gate full;do
    mkdir "$path"
    for l in 8 9 10 11 12;do ln -s "$reference/zoom/ic$l" "$path/ic$l";done
    if [[ $path == gate ]];then steps=2;else steps=12;fi
    sed -e "s/nstepmax=12$/nstepmax=$steps/" -e "s/riemann='llf'$/riemann='hllc'/" \
        "$reference/zoom/effective.nml" > "$path/effective.nml"
    for token in "nstepmax=$steps" "riemann='hllc'" 'courant_factor=0.8' 'slope_type=2' \
        'pressure_fix=.true.' 'cosmo=.true.' 'hydro=.true.' 'pic=.true.' 'poisson=.true.' 'use_fftw=.true.' \
        'levelmin=8' 'levelmax=13' 'abort_on_mg_nonconvergence=.true.' \
        'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' \
        'cooling=.true.' 'metal=.true.' 'sink=.false.' 'rt=.false.' 'dust_mass_enabled=.false.';do
        grep -Eq "^ +$token$" "$path/effective.nml"
    done
    (cd "$path";grep -vE '  (../ramses_final3d|reference.json|selected_inputs.sha256)$' \
       "$reference/zoom/matched.sha256" | sha256sum --status -c -)
    printf '%s/%s/effective.nml steps=%s\n' "$out" "$path" "$steps" >> output_policy.txt
done
printf 'Short LCDM hydro from z=99. L8-L12 IC and adaptive L13. One scheduled output at a=1.1 (z=-0.09091) beyond the run, tout=1e100 and periodic intervals 1e9. Zero dumps and backups. Text diagnostics and binary below 256 MiB. Available bytes %s.\n' "$free" >> output_policy.txt
cat output_policy.txt
sha256sum parents.sha256 output_policy.txt job.sbatch revision.txt ramses_final3d */effective.nml provenance/tools/*.py > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
module purge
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
for path in gate full;do
    if [[ $path == gate ]];then steps=2;else steps=12;grep -Fxq HLLC_HISTORY_CHECKED gate/COMPLETE;fi
    (cd "$path";srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml </dev/null > run.log 2>&1)
    test -z "$(find "$path" \( -name 'output_*' -o -name 'backup_*' -o -name '*.h5' \) -print -quit)"
    env -u LD_LIBRARY_PATH PYTHONPATH="$out/provenance/tools" /home/kjhan/miniconda3/bin/python -Bs - "$path" "$steps" <<'PY'
import json
from pathlib import Path
import sys
from lcdm_g434_stellar_history import history, thermal_difference
run = Path(sys.argv[1])
n = int(sys.argv[2])
report = history((run/"run.log").read_text(), None, n, allow_l13=True)
if n == 12:
    ref = json.loads(Path("gate/audit.json").read_text())
    assert [list(s) for s in report["main"][:2]] == ref["main"]
    assert json.loads(json.dumps(report["steps"][:2])) == ref["steps"]
    calls = ref["thermal"]["calls"]
    report["gate_thermal_difference"] = thermal_difference(report["thermal"]["calls"][:len(calls)],calls)
with (run/"audit.json").open("x") as f:
    json.dump(report,f,indent=2,allow_nan=False)
PY
    sha256sum "$path"/{audit.json,run.log} > "$path/artifacts.sha256"
    echo HLLC_HISTORY_CHECKED > "$path/COMPLETE"
done
sha256sum --status -c parents.sha256 inputs.sha256 gate/artifacts.sha256 full/artifacts.sha256
echo G434_HLLC_COMPLETE > COMPLETE
