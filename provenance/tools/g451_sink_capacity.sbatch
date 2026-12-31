#!/bin/bash
#SBATCH --job-name=rar-g451-sink-capacity-q
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_sink_capacity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_sink_capacity_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ ]]
[[ $SLURM_NTASKS == 4 && $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 2048 ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_sink_capacity.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"

src=$base/runs/g451_qbh_start_iAMkSz6a
prod=$base/runs/g451_first_q_1914869
release=$base/builds/g451_l13_q_cooling_1915893
(cd "$src"; grep -Fxq G451_QBH_BASELINE COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$release"; sha256sum --strict --status -c <(show g451_l13_q_cooling.sha256) parents.sha256)
(cd "$prod"; sha256sum --strict --status -c "$release/baseline.sha256")
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 2*1024**3 ))
out=$base/analysis/g451_sink_capacity_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cp "$prod/runtime.sh" .
cp "$release/ramses_final3d" .
cmp ramses_final3d "$release/ramses_final3d"
show g451_l13_q_cooling.sha256 >cooling_binary.sha256
show g451_cooling_reuse_compare.py >g451_cooling_reuse_compare.py
git -C "$repo" show "$rev:tests/check_qumond_cosmo_step.py" >check_qumond_cosmo_step.py
git -C "$repo" show "$rev:tests/check_grafic_zoom_reader.py" >check_grafic_zoom_reader.py
ln -s "$src/"{ic3,ic4,ic5,ssp} .
mkdir seed control expanded
sed 's/^ nstepmax=8$/ nstepmax=4/' "$src/continuous/effective.nml" >seed/effective.nml
cp "$src/reference/effective.nml" control/effective.nml
sed 's/^ nsinkmax=8$/ nsinkmax=2000/' control/effective.nml >expanded/effective.nml
cmp control/effective.nml <(sed 's/^ nsinkmax=2000$/ nsinkmax=8/' expanded/effective.nml)
for arm in seed control expanded; do
    for key in cosmo=.true. hydro=.true. pic=.true. poisson=.true. use_mond=.true. use_fftw=.true. \
        abort_on_mg_nonconvergence=.true. cooling=.true. metal=.true. sink=.true. agn=.true. \
        rt=.false. dust_mass_enabled=.false. noutput=1 aout=1.1 tout=1.0d100 fbackup=1000000000; do
        test "$(sed 's/^[[:space:]]*//' "$arm/effective.nml" | grep -Fxc "$key")" = 1
    done
done
for spec in seed:0:4:8 control:1:8:8 expanded:1:8:2000; do
    IFS=: read -r arm restart step capacity <<<"$spec"
    grep -Fxq " nrestart=$restart" "$arm/effective.nml"
    grep -Fxq " nstepmax=$step" "$arm/effective.nml"
    grep -Fxq " foutput=$step" "$arm/effective.nml"
    grep -Fxq " nsinkmax=$capacity" "$arm/effective.nml"
done
cat >policy.txt <<EOF
Native QUMOND restart test with four ranks and the production cooling executable.
Effective namelists are $out/seed/effective.nml, $out/control/effective.nml and $out/expanded/effective.nml.
The seed run stops at step 4 and the two restart arms stop at step 8. The arms use the same checkpoint and differ only in nsinkmax (8 or 2000).
noutput=1 uses the unreachable aout=1.1 and tout=1e100. The three jobs write one dump each through foutput=4 or 8, approximately 52 MiB per dump, with zero backups.
Admission requires 2 GiB of free space for the three snapshots and diagnostics. Available bytes $free.
EOF
sha256sum "$src/"{inputs.sha256,artifacts.sha256,continuous/effective.nml,reference/effective.nml} \
    "$prod/"{inputs.sha256,runtime.sh} "$release/"{COMPLETE,parents.sha256,baseline.sha256} >parents.sha256
sha256sum job.sbatch revision.txt runtime.sh cooling_binary.sha256 ramses_final3d *.py \
    {seed,control,expanded}/effective.nml >inputs.sha256
model=q
source runtime.sh
unset RAR_QUMOND_SECANT_GUESS
export RAR_QUMOND_EVOLVE_DT=0.05 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_SINK_SITE_LEDGER=1
env | grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
cat policy.txt
for arm in seed control expanded; do
    (
        cd "$arm"
        number=00001
        if [[ $arm != seed ]]; then
            ln -s ../seed/output_00001 .
            export RAR_HDF5_PRESERVE_HILBERT=1
            number=00002
        fi
        srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --distribution=block:block \
            --output=rank_%t.log --error=rank_%t.log ../ramses_final3d effective.nml </dev/null >launcher.log 2>&1
        shopt -s nullglob
        backups=(backup_*); logs=(rank_*.log); dumps=(output_*)
        expected=output_00001
        if [[ $arm != seed ]]; then expected='output_00001 output_00002'; fi
        [[ ${#backups[@]} == 0 && ${#logs[@]} == 4 && "${dumps[*]}" == "$expected" ]]
        for marker in 'Run completed' RAR_QUMOND_FFT_PRECOND_V1 RAR_QUMOND_EVOLVE_END_V1; do
            grep -Fq "$marker" rank_0.log
        done
        if [[ $arm != seed ]]; then
            grep -Fq STELLAR_SOURCE_RESTART_IDENTITY_PASS rank_0.log
            grep -Fq 'AGN checkpoint ledger restored: sinks=2' rank_0.log
        fi
        if grep -Eiq 'failed to converge|did not converge|NaN/Inf detected|ERROR:|FATAL:|MPI_ABORT|neg_cells= *[1-9]|godunov\+sync lev=|Increase nsinkmax' "${logs[@]}"; then exit 1; fi
        grep -Fxq "$number" "output_$number/COMPLETE"
        test ! -L "output_$number" && test -s "output_$number/data_$number.h5"
    )
done
env -u LD_LIBRARY_PATH -u PYTHONHOME -u PYTHONPATH -u PYTHONOPTIMIZE \
    /home/kjhan/miniconda3/bin/python -sB - <<'PY' >result.json
import h5py
import json
from pathlib import Path

from g451_cooling_reuse_compare import compare_native_snapshots

arms = ("control", "expanded")
files = [Path(arm) / "output_00002/data_00002.h5" for arm in arms]
result = compare_native_snapshots(files)
if result["step"] != 8 or result["stars"] <= 0 or result["sinks"] != 2:
    raise ValueError("The common restart did not preserve the seeded stellar and sink state")
prefix = "RAR_AGN_LOCATION_V1"
ledgers = [[line.split() for line in (Path(arm) / "rank_0.log").read_text().splitlines() if prefix in line]
           for arm in arms]
if not ledgers[0] or ledgers[0] != ledgers[1]:
    raise ValueError("The AGN deposition histories differ")
with h5py.File("seed/output_00001/data_00001.h5") as checkpoint:
    restored = int(checkpoint["sinks"].attrs["nsink"].item())
    step = int(checkpoint["header"].attrs["nstep_coarse"].item())
if step != 4 or restored != 2:
    raise ValueError("The input checkpoint must contain both seeded black holes")
print(json.dumps(dict(result, input_step=step, restored_sinks=restored, agn_deposits=len(ledgers[0]),
                      tested_sink_capacities=[8, 2000]), indent=2))
PY
sha256sum --strict --status -c inputs.sha256 parents.sha256
for dir in seed/output_00001 control/output_00002 expanded/output_00002; do
    test ! -L "$dir"
    sha256sum "$dir/"* >>snapshots.sha256
    printf '%s\n' "$out/$dir" >>cleanup.txt
done
rm -r -- "$out/seed/output_00001" "$out/control/output_00002" "$out/expanded/output_00002"
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 policy.txt runtime.txt \
    {seed,control,expanded}/{effective.nml,rank_*.log} result.json snapshots.sha256 cleanup.txt >artifacts.sha256
echo G451_QUMOND_SINK_CAPACITY_VERIFIED >COMPLETE
