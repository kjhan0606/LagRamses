#!/bin/bash
#SBATCH --job-name=rar-g434-lcdm-fresh-z66
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_fullphysics_fresh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_g434_fullphysics_fresh_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?committed runner revision}
gate_id=${2:?verified preflight job}
[[ $gate_id =~ ^[0-9]+$ ]]
runner=provenance/tools/lcdm_g434_fullphysics_fresh.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
gate=$base/runs/lcdm_g434_fullphysics_preflight_$gate_id
mode=${3:-z66}
case "$mode" in
    z66|audit66) qid=1765639; dump=00005; epoch=Z66 ;;
    z49|audit49) qid=1765640; dump=00006; epoch=Z49 ;;
    *) exit 2 ;;
esac
test "$gate_id" = 1767663
qumond=$base/runs/qumond_g434_sources_$qid
qumond_info=$qumond/output_$dump/info_$dump.txt
snapshot=$qumond/output_$dump/data_$dump.h5
(
    cd "$gate"
    grep -Fxq LCDM_G434_FULLPHYSICS_APPEND_FIRSTSTEP_VERIFIED COMPLETE
    sha256sum --strict --status -c artifacts.sha256 inputs.sha256
    grep -Fxq append tree_mode.txt
)
(
    cd "$qumond"
    grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
    sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
)
target=$(awk '$1=="aexp" && $2=="=" {printf "%.17g\n",$3}' "$qumond_info")
grep -Fq "  output_$dump/data_$dump.h5" "$qumond/checkpoint.sha256"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB - "$snapshot" "$target" "$epoch" <<'PY'
import sys,math,h5py
path,a,epoch=sys.argv[1:]
a=float(a)
with h5py.File(path) as f:
    h=f['header'].attrs
    assert math.isclose(a,h['aexp'].item(),rel_tol=1e-12)
    step=h['nstep_coarse'].item()
    assert h['qumond_source_generation'].item()==step
    if epoch=='Z66':
        assert step==195 and .015<=a<=.0152
    else:
        assert 195<step<=355 and .020<=a<=.0202
PY
make_deck() {
sed -e 's/^  nstepmax=1$/  nstepmax=128/' \
    -e "s/^  aout=1.1$/  aout=$target/" \
    -e '/^  noutput=1$/a\  match_aout=.true.' "$gate/effective.nml"
}
if [[ $mode == audit* ]];then
    out=$base/analysis/g434_full_sync_$SLURM_JOB_ID
    mkdir "$out"; cd "$out"
    cp "$0" job.sbatch
    echo "$rev" > revision.txt
    make_deck > candidate.nml
    git -C "$repo" show "$rev:provenance/results/lcdm_g434_fullphysics_fresh_1767882/effective.nml" > previous.nml
    if [[ $epoch == Z66 ]];then cmp previous.nml candidate.nml;fi
    sed "s/^  aout=0.0150190075407252$/  aout=$target/" previous.nml | cmp - candidate.nml
    sha256sum "$qumond_info" "$qumond/checkpoint.sha256" "$gate"/{effective.nml,inputs.sha256,artifacts.sha256} > inputs.sha256
    sha256sum candidate.nml previous.nml inputs.sha256 job.sbatch revision.txt > artifacts.sha256
    echo "G434_SYNC_VERIFIED $epoch" > COMPLETE
    exit 0
fi
free=$(df -B1 --output=avail "$base"|tail -1)
budget=68719476736
test "$free" -gt $((2*budget))
root=$base/runs/lcdm_g434_fullphysics_fresh_${SLURM_JOB_ID:?}
if [[ $mode == z49 ]];then
    [[ $4 =~ ^[0-9]+$ ]]
    stage=$base/analysis/g434_full_sync_$4
    (cd "$stage";grep -Fxq 'G434_SYNC_VERIFIED Z49' COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cmp "$stage/job.sbatch" "$0"
    cmp "$stage/candidate.nml" "$root/effective.nml"
    make_deck | cmp - "$root/effective.nml"
    mkdir "$root/claimed"
else
    mkdir "$root"
    make_deck > "$root/effective.nml"
fi
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$gate" > gate_path.txt
cp "$gate/executable_revision.txt" .
# Reuse the exact binary, IC links and calibrated stellar tables of the gate.
cp "$gate/ramses_final3d" .
grep '  ramses_final3d$' "$gate/inputs.sha256" | sha256sum --strict --status -c -
for level in 8 9 10 11 12; do ln -s "$gate/ic$level" "ic$level"; done
ln -s "$gate/ssp" ssp
for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.true.' 'poisson=.true.' 'use_mond=.false.' 'use_fftw=.true.' 'nrestart=0' 'nstepmax=128' 'noutput=1' "aout=$target" 'match_aout=.true.' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' 'levelmin=8' 'levelmax=13' 'nsubcycle=12*1' 'abort_on_mg_nonconvergence=.true.' 'sink=.true.' 'sink_AGN=.true.' 'agn=.true.' 'cooling=.true.' 'metal=.true.' 'eps_star=0.01' 'rt=.false.' 'dust_mass_enabled=.false.'; do
    sed 's/^[[:space:]]*//' effective.nml | grep -Fx "$setting" >/dev/null
done
git -C "$repo" show "$rev:provenance/tools/g434_sink_tree_summary.py" > analyze_tree.py
printf '%s\n' 'Group 434 LCDM full-physics zoom from original z99 ICs to the verified QUMOND checkpoint.' \
    "effective_namelist=$root/effective.nml" "noutput=1 aout=$target z=$(awk -v a="$target" 'BEGIN {printf "%.9f",1/a-1}') tout=1e100" \
    'nstepmax=128 is a fallback only. foutput=fbackup=1000000000. One final HDF5 snapshot, no backups.' \
    "Estimated 25 to 35 GB from the earlier matched-epoch run; allowed bytes=$budget free_bytes=$free." \
    'Same stellar/AGN controls as the verified preflight, with active CDM particles. Dust and RT disabled.' > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt gate_path.txt executable_revision.txt ramses_final3d effective.nml analyze_tree.py output_policy.txt \
    "$gate/artifacts.sha256" "$gate/inputs.sha256" "$qumond_info" "$qumond/checkpoint.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
for key in ${!RAR_@}; do unset "$key"; done
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_GLOBAL_INVENTORY=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_SINK_TREE_APPEND_REBUILD=1 RAR_SINK_TREE_AUDIT=summary
srun --mpi=pmi2 --cpu-bind=cores ./ramses_final3d effective.nml </dev/null > run.log 2>&1
for marker in 'IC/namelist omega_b consistent' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'RAR_SINK_TREE_APPEND_REBUILD_V1' 'Run completed'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'failed to converge|NaN/Inf detected|MPI_ABORT|ERROR:|FATAL:' run.log; then exit 1; fi
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#outputs[@]}" = 1
test "${#backups[@]}" = 0
test -f output_00001/COMPLETE
test "$(stat -c %s output_00001/data_00001.h5)" -lt "$budget"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B analyze_tree.py . --ranks 8 --expected-cdm 75559226 > tree_summary.json
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B - "$target" <<'PY'
import json
import math
from pathlib import Path
import sys
import h5py

snapshot = Path('output_00001/data_00001.h5')
with h5py.File(snapshot, 'r') as data:
    header = data['header'].attrs
    aexp = float(header['aexp'].item())
    if not math.isclose(aexp, float(sys.argv[1]), rel_tol=1e-10):
        raise ValueError('LCDM output missed the QUMOND epoch')
    if int(header['levelmin'].item()) != 8 or not (float(header['omega_m'].item()) > float(header['omega_b'].item()) > 0):
        raise ValueError('Unexpected LCDM header')
    if 'hydro' not in data:
        raise ValueError('Missing hydro fields')
    summary = dict(aexp=aexp, redshift=1/aexp-1, file_bytes=snapshot.stat().st_size,
                   coarse_step=int(header['nstep_coarse'].item()), file_groups=sorted(data.keys()))
Path('verification.json').write_text(json.dumps(summary, indent=2)+'\n')
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 run.log verification.json tree_summary.json sink_tree_audit_rank*.txt output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > artifacts.sha256
printf '%s\n' "LCDM_G434_FULLPHYSICS_FRESH_${epoch}_VERIFIED" > COMPLETE
