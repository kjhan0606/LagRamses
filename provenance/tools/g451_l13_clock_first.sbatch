#!/bin/bash
#SBATCH --job-name=rar-g451-l13-clock-stage
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:40:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_clock_first_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_clock_first_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1 mode=$2
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_l13_clock_first.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
if [[ $mode == stage || $mode == stage-stellar ]]; then
    [[ $# == 5 && "$3:$4:$5" =~ ^[1-9][0-9]*:[1-9][0-9]*:[1-9][0-9]*$ ]]
    [[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
    [[ $3 != "$4" && $3 != "$5" && $4 != "$5" ]]
    build=$base/builds/g451_l13_clock_$5
    donor=$base/builds/g451_capped_reader_l_1911552
    if [[ $mode == stage ]]; then
        pair=$base/analysis/g451_l13_report_first_$3
        run=$base/runs/g451_l13_epoch_l_$4
        data=output_00001/data_00001.h5
        pair_marker='G451_L13_REPORT_VERIFIED first'
        writer_marker='G451_L13_EPOCH_VERIFIED l'
        report=report.json
        prep_mode=prepare
        runtime=$run/runtime.sh
        frame='First G451 L13 gas peak'
    else
        # The joint analysis binds the Lambda CDM writer and output number.
        shopt -s nullglob
        pairs=("$base"/analysis/g451_l13_z*_pair_"$3")
        [[ ${#pairs[@]} == 1 ]]
        pair=${pairs[0]}
        name=${pair##*/}
        [[ $name =~ ^g451_l13_(z(0|[1-9][0-9]?))_pair_[1-9][0-9]*$ ]]
        epoch=${BASH_REMATCH[1]}
        pair_marker="G451_L13_${epoch^^}_PAIR_VERIFIED"
        writer_marker="G451_L13_${epoch^^}_VERIFIED l"
        report=stellar_rar.json
        prep_mode=prepare-stellar
        frame="G451 L13 stellar frame at $epoch"
        run=$base/runs/g451_l13_${epoch}_l_$4
        runtime=$run/zoom_hydro_runtime.sh
        read -r label snapshot qumond extra <"$pair/snapshots.txt"
        [[ $label == l13-"$epoch" && $snapshot == "$run/"* && -n $qumond && -z $extra ]]
        data=${snapshot#"$run/"}
        [[ $data =~ ^output_([0-9]{5})/data_([0-9]{5})[.]h5$ ]]
        [[ ${BASH_REMATCH[1]} == "${BASH_REMATCH[2]}" ]]
    fi
    (cd "$pair"; test ! -e FAILED; grep -Fxq "$pair_marker" COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    (cd "$run"; test ! -e FAILED && test -f "$data" && test ! -L "$data"
     grep -Fxq "$writer_marker" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256 checkpoint.sha256)
    (cd "$build"; grep -Fxq G451_L13_FORCE_CLOCK_BUILT COMPLETE
     sha256sum --strict --status -c artifacts.sha256 binary.sha256 parents.sha256)
    grep -Fxq "$(sha256sum "$run/checkpoint.sha256")" "$pair/parents.sha256"
    grep -Fxq "$(sha256sum "$donor/binary.sha256")" "$build/parents.sha256"
    cmp "$run/ramses_final3d" "$donor/source/bin/ramses_final3d"
    free=$(df -B1 --output=avail "$base" | tail -1)
    (( free > 4*1024**3 ))
    out=$base/analysis/g451_l13_clock_first_stage_$SLURM_JOB_ID
    mkdir "$out"; cd "$out"
    trap 'echo "$LINENO" >FAILED' ERR
    cp "$0" job.sbatch
    echo "$rev" >revision.txt
    output=${data%%/*}
    printf '%s\n' "$run" >source.txt
    printf '%s\n' "$output" >output.txt
    if [[ $mode == stage-stellar ]]; then
        memory=$("$py" -sB -c 'import json,sys; print(json.load(open(sys.argv[1]))["rank_gib"])' "$run/policy.json")
        [[ $memory =~ ^[1-9][0-9]?$ && $memory -le 31 ]]
        resources=(--mem-per-cpu="${memory}G")
        replay_name=rar-g451-l13-stellar-clock-replay
    else
        memory=0
        resources=(--mem=400G --ntasks-per-node=16)
        replay_name=rar-g451-l13-clock-replay
    fi
    printf '%s\n' "$memory" >memory.txt
    printf '%s\n' "$frame. One diagnostic integration step. noutput=1 at unreachable aout=1.1." \
        "Effective input: $out/effective.nml. New snapshots and backups: 0. Free bytes: $free." >policy.txt
    sha256sum "$pair"/{COMPLETE,artifacts.sha256,"$report"} "$run"/{artifacts.sha256,inputs.sha256,checkpoint.sha256} \
        "$build"/{artifacts.sha256,binary.sha256} >parents.sha256
    for f in g451_l13_clock g451_force_clock_check g451_force_points rar_zoom_ring_forces rar_zoom_gas_rotation \
        ramses_snapshot_units ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49; do
        show "$f.py" >"$f.py"
    done
    "$py" -sB g451_l13_clock.py "$prep_mode" "$run/$data" "$pair/$report" 32 >measurement.json
    status=$("$py" -sB -c 'import json; print(json.load(open("measurement.json"))["status"])')
    if [[ $status != prepared ]]; then
        sha256sum job.sbatch revision.txt source.txt output.txt memory.txt policy.txt parents.sha256 \
            *.py measurement.json >artifacts.sha256
        echo G451_L13_FORCE_CLOCK_FRAME_UNRESOLVED >COMPLETE
        exit 0
    fi
    mkdir "$output"
    number=${output#output_}
    for field in COMPLETE "info_$number.txt" "header_$number.txt" "data_$number.h5"; do
        test -f "$run/$output/$field"
        ln -s "$run/$output/$field" "$output/"
    done
    if [[ -f $run/$output/POISSON_PHI_VALID ]]; then
        grep -Fxq LAGRAMSES_POISSON_PHI_VALID_V1 "$run/$output/POISSON_PHI_VALID"
        ln -s "$run/$output/POISSON_PHI_VALID" "$output/"
    fi
    for name in ic{8..13} ssp; do ln -s "$run/$name" .; done
    cp "$build/source/bin/ramses_final3d" .
    cp "$runtime" runtime.sh
    "$py" -sB - "$run/effective.nml" "$output" <<'PYCODE' >effective.nml
import json
from pathlib import Path
import re
import sys

text = Path(sys.argv[1]).read_text()
step = json.loads(Path("measurement.json").read_text())["step"]

def set_once(key, expected, value):
    global text
    pattern = rf"(?m)^([ \t]*{key}=){expected}$"
    text, replacements = re.subn(pattern, lambda match: match[1] + value, text)
    if replacements != 1:
        raise ValueError(f"Unexpected checkpoint setting for {key}")

set_once("nrestart", r"\d+", str(int(sys.argv[2].removeprefix("output_"))))
set_once("nstepmax", r"\d+", str(step + 1))
set_once("aout", r"[0-9.Ee+-]+", "1.1")
formats = [row.strip() for row in text.splitlines() if row.strip().startswith("informat=")]
if not formats:
    set_once("outformat", "'hdf5'", "'hdf5'\n informat=\"hdf5\"")
elif formats != ['informat="hdf5"']:
    raise ValueError("Force replay requires a native HDF5 restart")
for line in ("noutput=1", "tout=1.0d100", "foutput=1000000000", "fbackup=1000000000",
             "match_aout=.true.", "levelmin=8", "levelmax=20", "nsubcycle=13*1",
             "use_mond=.false.", "poisson=.true.", "use_fftw=.true.", "hydro=.true.",
             "cosmo=.true.", "abort_on_mg_nonconvergence=.true."):
    if [row.strip() for row in text.splitlines()].count(line) != 1:
        raise ValueError(f"Unexpected diagnostic policy for {line}")
print(text, end="")
PYCODE
    sha256sum --strict --status -c parents.sha256
    sha256sum job.sbatch revision.txt source.txt output.txt memory.txt policy.txt parents.sha256 *.py measurement.json \
        geometry.json clock_cells.txt checkpoint_sample.npy effective.nml runtime.sh ramses_final3d >inputs.sha256
    test -z "$(squeue -h -u "$USER" -n "$replay_name" -o '%i')"
    opts=(--no-requeue --kill-on-invalid-dep=yes --job-name="$replay_name" --dependency="afterok:$SLURM_JOB_ID"
          --partition=normal,normal1,normal2 --ntasks=32 --cpus-per-task=1 "${resources[@]}"
          --time=01:00:00 "$out/job.sbatch" "$rev" replay "$SLURM_JOB_ID")
    sbatch --test-only "${opts[@]}" >replay-preflight.txt 2>&1
    submitted=$(sbatch --parsable "${opts[@]}")
    replay=${submitted%%;*}
    [[ $replay =~ ^[1-9][0-9]*$ ]]
    scontrol write batch_script "$replay" replay.spooled.sbatch >/dev/null
    cmp job.sbatch replay.spooled.sbatch
    printf '%s\n' "$replay" >replay.job
    sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 replay-preflight.txt replay.job >artifacts.sha256
    echo G451_L13_FORCE_CLOCK_STAGED >COMPLETE
    exit 0
fi

[[ $mode == replay && $# == 3 && $3 =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 32 ]]
stage=$base/analysis/g451_l13_clock_first_stage_$3
cd "$stage"
grep -Fxq G451_L13_FORCE_CLOCK_STAGED COMPLETE
grep -Fxq "$SLURM_JOB_ID" replay.job
cmp "$0" job.sbatch
mkdir claimed
trap 'echo "$LINENO" >REPLAY_FAILED' ERR
sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256
read -r run <source.txt
read -r output <output.txt
read -r memory <memory.txt
if [[ $memory == 0 ]]; then
    [[ $SLURM_NTASKS_PER_NODE == 16 && $SLURM_MEM_PER_NODE == 409600 ]]
else
    [[ $SLURM_MEM_PER_CPU == $((memory * 1024)) ]]
fi
number=${output#output_}
test "$output/data_$number.h5" -ef "$run/$output/data_$number.h5"
(cd "$run"; sha256sum --strict --status -c checkpoint.sha256)
printf '%s\n' "$SLURM_JOB_ID" >claimed/jobid
out=$stage
model=l
source runtime.sh
export RAR_HDF5_PRESERVE_HILBERT=1 RAR_STELLAR_BIRTH_LEDGER=1
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null >launcher.log 2>&1
shopt -s nullglob
dumps=(output_*); backups=(backup_*); logs=(rank_*.log); samples=(clock_[0-9]*.txt)
[[ "${dumps[*]}" == "$output" && ${#backups[@]} == 0 && ${#logs[@]} == 32 && ${#samples[@]} == 32 ]]
for marker in 'Run completed' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE'; do
    grep -Fq "$marker" rank_0.log
done
test "$(grep -c 'Time elapsed since last coarse step:' rank_0.log)" = 1
if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log; then exit 1; fi
"$py" -sB g451_l13_clock.py compare . 32 >comparison.json
sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256
sha256sum rank_*.log launcher.log clock_[0-9]*.txt >samples.sha256
sha256sum artifacts.sha256 inputs.sha256 parents.sha256 claimed/jobid samples.sha256 rings.csv comparison.json >replay.sha256
echo G451_L13_FORCE_CLOCK_MEASURED >REPLAY_COMPLETE
