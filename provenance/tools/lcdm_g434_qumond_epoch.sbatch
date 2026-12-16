#!/bin/bash
#SBATCH --job-name=rar-g434-epoch
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_qumond_epoch_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_qumond_epoch_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?Pass the full runner revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/lcdm_g434_qumond_epoch.sbatch")
standard=$base/runs/lcdm_g434_hllc_1762380
steps=2
expected_step=24
min_scale=0.0101527461384041
max_scale=0.01108
case "${2:-step8}" in
    step8) qumond=$base/runs/qumond_g434_sources_1764313; output=00002 ;;
    step24) qumond=$base/runs/qumond_g434_sources_1764616; output=00003 ;;
    step72)
        qumond=$base/runs/qumond_g434_sources_1765622
        output=00004
        expected_step=72
        max_scale=0.01165
        steps=4
        ;;
    z65)
        qumond=$base/runs/qumond_g434_sources_1765639
        output=00005
        expected_step=from_summary
        min_scale=0.015
        max_scale=0.0152
        steps=12
        ;;
    z49)
        qumond=$base/runs/qumond_g434_sources_1765640
        output=00006
        expected_step=from_summary
        min_scale=0.020
        max_scale=0.0203
        steps=12
        ;;
    *) echo "Expected step8, step24, step72, z65, or z49" >&2; exit 2 ;;
esac
qumond_info=$qumond/output_$output/info_$output.txt
parent=$base/runs/lcdm_g434_twelve_from_1752802/zoom
ic=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
(
    cd "$standard"
    printf '%s\n' \
        '3a4f592c18ccb3bc1f544bae647176c0a0aaa11f13939aa164e17c1e2b2cb5a6  inputs.sha256' \
        '99998587bb8c579aaa2a11a9b05defba33bc6147025d0b40cd059438daede541  parents.sha256' \
        '13f19fe80de51c4182c806e2406d32c4e1cbcbdedb5ab3d8bee9e2a9746c8a74  full/run.log' | sha256sum --strict --status -c
    sha256sum --strict --status -c inputs.sha256 parents.sha256
    grep -Fq 'Run completed' full/run.log
)
(
    cd "$qumond"
    grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
    if [[ "$output" == 00002 ]]; then
        printf '%s\n' \
            'f51004895a630fe66ed9943a897f86f43a87f2560f674a07aa4d48818a54b05a  artifacts.sha256' \
            '84f223af5c22527207ed7208208e70ce0dfa113bfeec56d54f6d30df6ded65ac  checkpoint.sha256' \
            '73d19cd54d9d9b0d8f4afdac9730f3eba213a735b6d558a4f55e7bbd15c7c373  output_00002/info_00002.txt' |
            sha256sum --strict --status -c
    else
        sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
        test -f "output_$output/data_$output.h5" && test ! -L "output_$output/data_$output.h5"
    fi
)
target=$(awk '$1=="aexp" && $2=="=" {printf "%.17g\n",$3}' "$qumond_info")
if [[ "$output" == 00002 ]]; then
    test "$target" = 0.0101527461384041
else
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB - \
        "$qumond/output_$output/data_$output.h5" "$target" "$expected_step" "$min_scale" "$max_scale" \
        "$qumond/summary.json" <<'PYTHON'
import json
import math
from pathlib import Path
import sys

import h5py

with h5py.File(sys.argv[1], "r") as checkpoint:
    header = checkpoint["header"].attrs
    epoch = float(header["aexp"].item())
    expected_step = (
        json.loads(Path(sys.argv[6]).read_text())["final_coarse_step"]
        if sys.argv[3] == "from_summary" else int(sys.argv[3])
    )
    if int(header["nstep_coarse"].item()) != expected_step:
        raise ValueError("Unexpected coarse step in the QUMOND checkpoint")
    if not float(sys.argv[4])-1.e-13 <= epoch <= float(sys.argv[5]):
        raise ValueError("Epoch is outside the registered LCDM early-time bracket")
    if not math.isclose(epoch, float(sys.argv[2]), rel_tol=1e-12):
        raise ValueError("Checkpoint header and info disagree")
PYTHON
fi
redshift=$(awk -v a="$target" 'BEGIN {printf "%.9f",1/a-1}')
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -ge 107374182400
root=$base/runs/lcdm_g434_qumond_epoch_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
cp "$standard/ramses_final3d" .
ln -s "$standard/ssp" ssp
mkdir zoom
(
    cd "$ic"
    sha256sum --strict --status -c "$parent/selected_inputs.sha256"
)
(
    cd zoom
    for level in 8 9 10 11 12; do ln -s "$parent/ic$level"; done
    grep -E '  (ic[0-9]+/|../ssp/|../ramses_final3d)' "$parent/matched.sha256" > donor.sha256
    sha256sum --strict --status -c donor.sha256
    sed -e "s/^  nstepmax=12$/  nstepmax=$steps/" \
        -e 's/^  noutput=1$/  noutput=2\n  match_aout=.true./' \
        -e "s/^  aout=1.1$/  aout=$target,1.1/" \
        -e 's/^  tout=1.0d100$/  tout=1.0d100,1.0d100/' \
        "$standard/full/effective.nml" > effective.nml
    for token in "nstepmax=$steps" 'noutput=2' 'match_aout=.true.' "aout=$target,1.1" 'tout=1.0d100,1.0d100' \
        'foutput=1000000000' 'fbackup=1000000000' "riemann='hllc'" 'levelmin=8' 'levelmax=13' \
        'cosmo=.true.' 'pic=.true.' 'hydro=.true.' 'poisson=.true.' 'use_fftw=.true.' 'use_mond=.false.' \
        'abort_on_mg_nonconvergence=.true.' 'cooling=.true.' 'metal=.true.' 'sink=.false.' \
        'rt=.false.' "radiation_transport='none'" 'dust_mass_enabled=.false.'; do
        grep -Fxq "  $token" effective.nml
    done
)
printf '%s\n' 'Group 434 LCDM shared-scale-factor short evolution with HLLC hydro and CDM.' \
    "effective_namelist=$root/zoom/effective.nml" "first_output_a=$target z=$redshift" "matched_qumond_checkpoint=$qumond/output_$output" \
    "noutput=2. The second aout=1.1 lies beyond nstepmax=$steps. Both tout values are 1e100." \
    'foutput=fbackup=1000000000. Expect one HDF5 snapshot and no backups.' \
    "Estimated snapshot 20.9 to 28.1 GB. Allowed snapshot bytes 51539607552. Free bytes $free." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt ramses_final3d zoom/{effective.nml,donor.sha256} output_policy.txt \
    "$qumond_info" "$qumond/checkpoint.sha256" "$qumond/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for name in ${!RAR_@}; do unset "$name"; done
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
export RAR_IC_DENSITY_DIAGNOSTICS=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
(
    cd zoom
    srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml </dev/null > run.log 2>&1
    grep -Fq 'FFT direct solve DONE' run.log
    grep -Fq 'Run completed' run.log
    if grep -Eiq 'failed to converge|NaN/Inf detected|MPI_ABORT|ERROR:' run.log; then
        exit 1
    fi
    test "$(find . -maxdepth 1 -type d -name 'output_[0-9]*' | wc -l)" -eq 1
    test -z "$(find . -maxdepth 1 -type d -name 'backup_[0-9]*' -print -quit)"
    test -e output_00001/COMPLETE
    test "$(du -sb output_00001 | cut -f1)" -le 51539607552
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB - "$target" <<'PY'
import json
import math
from pathlib import Path
import sys

import h5py

snapshot = Path("output_00001/data_00001.h5")
with h5py.File(snapshot) as data:
    header = data["header"].attrs
    aexp = float(header["aexp"].item())
    assert math.isclose(aexp, float(sys.argv[1]), rel_tol=1e-10, abs_tol=0)
    assert int(header["levelmin"].item()) == 8
    assert float(header["omega_m"].item()) > float(header["omega_b"].item()) > 0
    assert "hydro" in data
    report = dict(aexp=aexp, redshift=1/aexp-1, file_bytes=snapshot.stat().st_size,
                  coarse_step=int(header["nstep_coarse"].item()), file_groups=sorted(data.keys()))
Path("verification.json").write_text(json.dumps(report, indent=2)+"\n")
PY
)
sha256sum --strict --status -c inputs.sha256
sha256sum zoom/{run.log,verification.json,output_00001/{info_00001.txt,data_00001.h5}} \
    inputs.sha256 > artifacts.sha256
printf '%s\n' G434_LCDM_MATCHED_SCALE_FACTOR_VERIFIED > COMPLETE
