#!/bin/bash
#SBATCH --job-name=rar-g451-q29-capture
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=6G
#SBATCH --time=00:40:00
#SBATCH --nice=2000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q29_capture_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q29_capture_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
prior=$base/runs/g451_z29_q_1913546
tested=$base/runs/g451_qdirect_capture_quTKUM88
checkpoint=output_00006/data_00006.h5
rev=$1
root=$2
[[ $# == 2 && $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
py(){
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE OPENBLAS_NUM_THREADS=1 \
        MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -sB "$@"
}
space(){
    local free
    free=$(df -PB1 . | awk 'END {print $4}')
    ((free > 24*1024**3))
    echo "available_bytes=$free"
}
cmp "$0" <(show provenance/tools/g451_q29_capture.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
grep -Fxq 'G451_QDIRECT_CAPTURE_VERIFIED' "$tested/COMPLETE"
grep -Fxq 'G451_Z29_VERIFIED q' "$prior/COMPLETE"
test ! -e "$prior/FAILED"
test ! -e "$tested/FAILED"

if [[ $root == stage ]]; then
    root=$(mktemp -d "$base/runs/g451_q29_capture_XXXXXXXX")
    cd "$root"
    cp "$0" job.sbatch
    echo "$rev" >revision.txt
    for f in g451_q29_capture test_g451_q29_capture g451_q29_remap g451_z39_fft_replay g451_regrid \
             g451_rank_epoch g451_writer test_g451_z39_replay test_g451_q29_remap; do
        show "provenance/tools/$f.py" >"$f.py"
    done
    for f in check_qumond_cosmo_step check_grafic_zoom_reader; do show "tests/$f.py" >"$f.py"; done
    show provenance/results/g451_region_history_1860287/parent_cells.csv.gz >parent_cells.csv.gz
    cmp "$tested/artifacts.sha256" <(show provenance/results/g451_qdirect_capture_1924549/artifacts.sha256)
    cmp "$prior/artifacts.sha256" <(show provenance/results/g451_z29_q_1913546/artifacts.sha256)
    cp "$prior/zoom_hydro_runtime.sh" .
    cat >parents.sha256 <<PARENTS
24093b2f2fdb0274c8377f4ea76eca9b18fcc3e0b14a39cdd54dd92268f72b7b  $tested/artifacts.sha256
ec33df03f923b5373526350e2599ba4baa30d4401d5f3408ef1388344b784782  $tested/ramses_final3d
9467bdecc2f5260dd0568a7084b3deddaa2c9f357db6cdd40bf1a1cc3e7564c1  $tested/result.json
17026dd003bf7cd4bd6b3c25ed59be25dc36c10de4e99ced83ca7cb63382e9e2  $prior/artifacts.sha256
35876fd3e0a19aa336f0398683b6b2ff7c51de3f762369cc6dec79716859f958  $prior/checkpoint.sha256
7b5be2fc8587bf7f1a873bdee80d1b50cbb95bc4cc46848e850815ac03186f78  $prior/ramses_final3d
c01efe7ef06a70885c850a7694789477c88103848b8736b880829215c3c1f7e0  $prior/effective.nml
141de52797318a506881ed8ff755f5c1b97d3d15814b6ca6a18c95ea968ca334  zoom_hydro_runtime.sh
PARENTS
    sha256sum --strict --quiet -c parents.sha256
    grep -Fxq 'f04823be97aef9c2cbc5005cb1dce7b32d5177ac' "$tested/revision.txt"
    grep -Fxq 1924549 "$tested/claimed/id"
    py -m unittest -v test_g451_q29_capture test_g451_q29_remap test_g451_z39_replay >tests.txt 2>&1
    py g451_q29_capture.py stage
    {
        echo "Short G451 gas evolution from z=29 (a=1/30), step 959. Three runs, 64 ranks each."
        for name in original promote resume; do
            realpath "$name/effective.nml"
            grep -E '^ (nrestart|nstepmax|noutput|aout|tout|foutput|fbackup)=' "$name/effective.nml"
        done
        echo "Only promote saves step 960 near a=0.03339, z=28.95. Original and resume end at 961."
        echo "One HDF5 dump estimated at 10989900008 bytes, 16 GiB allowance, no backups. Total budget 24 GiB."
        space
    } >policy.txt
    sha256sum *.py revision.txt policy.txt parent_cells.csv.gz job.sbatch parents.sha256 tests.txt \
        */effective.nml zoom_hydro_runtime.sh >inputs.sha256
    cat policy.txt
    echo "RUN_ROOT=$root"
    exit 0
fi

[[ $root == "$base"/runs/g451_q29_capture_???????? && $SLURM_NTASKS == 64 && $SLURM_CPUS_PER_TASK == 1 ]]
cd "$root"
test "$root" = "$(pwd -P)"
mkdir claimed
echo "$SLURM_JOB_ID" >claimed/id
trap 'echo "$LINENO" >FAILED' ERR
cmp "$0" job.sbatch
grep -Fxq "$rev" revision.txt
sha256sum --strict --quiet -c inputs.sha256 parents.sha256
cat policy.txt
space
(cd "$prior"; sha256sum --strict --quiet -c inputs.sha256 artifacts.sha256 checkpoint.sha256)
stat -Lc '%d %i %s %y %z' "$prior/$checkpoint" >source.before
py g451_q29_capture.py check
for arm in original promote resume; do
(
    cd "$arm"
    out=$PWD model=q
    for item in ssp ic{8..12}; do ln -s "$prior/$item" .; test -e "$item"; done
    source ../zoom_hydro_runtime.sh
    export RAR_HDF5_PRESERVE_HILBERT=1 RAR_STELLAR_BIRTH_LEDGER=1 RAR_QUMOND_GUESS_SAMPLE=1
    [[ $I_MPI_FABRICS == shm:ofi && $I_MPI_OFI_PROVIDER == tcp && $RAR_QUMOND_MPI_FFT == 1 ]]
    exe=$prior/ramses_final3d
    if [[ $arm != original ]]; then
        exe=$tested/ramses_final3d
        export RAR_QUMOND_POST_FEEDBACK_CAPTURE=1
    fi
    number=00006
    input=$prior
    if [[ $arm == resume ]]; then
        number=00007
        input=$root/promote
    fi
    mkdir "output_$number"
    for file in COMPLETE "info_$number.txt" "data_$number.h5"; do
        test -f "$input/output_$number/$file"
        ln -s "$input/output_$number/$file" "output_$number/"
    done
    env | grep -E '^(RAR_|PHASE0_|I_MPI_)' | sort >runtime.txt
    srun --exact --ntasks=64 --cpus-per-task=1 --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
        --output=rank_%t.log --error=rank_%t.log "$exe" effective.nml </dev/null >launcher.log 2>&1
    shopt -s nullglob
    dumps=(output_*) backups=(backup_*) logs=(rank_*.log)
    expected="output_$number"
    if [[ $arm == promote ]]; then expected="output_00006 output_00007"; fi
    [[ "${dumps[*]}" == "$expected" && ${#backups[@]} == 0 && ${#logs[@]} == 64 ]]
    grep -Fq 'Run completed' rank_0.log
    grep -Fq 'RAR_QUMOND_FFT_PRECOND_V1' rank_0.log
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "${logs[@]}"; then
        false
    fi
    sha256sum "${logs[@]}" launcher.log runtime.txt >logs.sha256
)
    if [[ $arm == promote ]]; then
        py g451_q29_capture.py checkpoint >checkpoint.json
        sha256sum promote/output_00007/{COMPLETE,info_00007.txt,data_00007.h5} >test_output.sha256
    fi
done
py g451_q29_capture.py compare >comparison.json
sha256sum --strict --quiet -c inputs.sha256 parents.sha256 test_output.sha256
stat -Lc '%d %i %s %y %z' "$prior/$checkpoint" >source.after
cmp source.before source.after
sha256sum inputs.sha256 parents.sha256 claimed/id */logs.sha256 comparison.json checkpoint.json \
    source.before source.after test_output.sha256 >artifacts.sha256
sha256sum --strict --quiet -c artifacts.sha256
# Retire only the scratch checkpoint created in this job, after the analysis passed.
py - "$root" "$SLURM_JOB_ID" <<'PY'
import json
import os
from pathlib import Path
import stat
import sys

root = Path(sys.argv[1])
assert root == Path.cwd().resolve() and (root/"claimed/id").read_text().strip() == sys.argv[2]
scratch = root/"promote/output_00007/data_00007.h5"
alias = root/"resume/output_00007/data_00007.h5"
assert scratch.resolve(strict=True) == scratch and alias.is_symlink() and alias.resolve(strict=True) == scratch
s = scratch.lstat()
assert stat.S_ISREG(s.st_mode) and s.st_nlink == 1 and s.st_uid == os.getuid()
assert 0 < s.st_size <= 16*1024**3 and s.st_size == json.loads(Path("checkpoint.json").read_text())["bytes"]
name = str(scratch.relative_to(root))
digest, = [row[:64] for row in Path("test_output.sha256").read_text().splitlines() if row[64:] == "  "+name]
with open("removed.tsv", "x") as stream:
    stream.write("path\tbytes\tallocated_bytes\tsha256\n")
    alias.unlink()
    assert scratch.lstat().st_ctime_ns == s.st_ctime_ns
    scratch.unlink()
    assert not os.path.lexists(scratch) and not os.path.lexists(alias)
    stream.write(f"runs/{root.name}/{name}\t{s.st_size}\t{s.st_blocks*512}\t{digest}\n")
    stream.flush()
    os.fsync(stream.fileno())
PY
sha256sum removed.tsv >>artifacts.sha256
echo G451_Q29_CAPTURE_RESTART_VERIFIED >COMPLETE
