#!/bin/bash
#SBATCH --job-name=rar-dwarf-timeout-continue
#SBATCH --partition=normal
#SBATCH --ntasks=24
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=2-00:00:00
#SBATCH --signal=USR1@3600
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_timeout_continue_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_timeout_continue_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
gate=$base/runs/dwarf_timeout_replay_1779473
parent=$base/runs/dwarf_z0_resume_1774170
inspection=$base/analysis/dwarf_timeout_checkpoint_1779176
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dwarf_timeout_continue.sbatch")
test "${SLURM_NTASKS:?}" = 24
(cd "$gate"; sha256sum --strict --status -c artifacts.sha256)
root=$base/runs/dwarf_z0_resume_${SLURM_JOB_ID:?}
mkdir "$root"; cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
if grep -Fxq DWARF_TIMEOUT_REPLAY_NOT_NEEDED "$gate/COMPLETE"; then
    grep -Fxq DWARF_Z0_RESUME_VERIFIED "$parent/COMPLETE"
    printf '%s\n' 'Original parent reached verified z=0. No continuation or snapshot is needed.' > output_policy.txt
    sha256sum job.sbatch revision.txt output_policy.txt > artifacts.sha256
    echo DWARF_Z0_CONTINUATION_NOT_NEEDED > COMPLETE
    exit 0
fi
grep -Fxq DWARF_TIMEOUT_REPLAY_VERIFIED "$gate/COMPLETE"
(cd "$gate"; sha256sum --strict --status -c inputs.sha256)
(cd "$inspection"; grep -Fxq DWARF_TIMEOUT_CHECKPOINT_INVENTORY_VERIFIED COMPLETE
    sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cmp "$gate/checkpoint.json" "$inspection/inspection.json"
cmp "$gate/ramses_final3d" "$parent/ramses_final3d"
py=/home/kjhan/miniconda3/bin/python
read -r number step aexp digest < <(env -u LD_LIBRARY_PATH "$py" -IsB - "$gate/checkpoint.json" "$gate/comparison.json" <<'PY'
import json,sys
x=json.load(open(sys.argv[1])); c=json.load(open(sys.argv[2]))
assert x['parent_job']=='1774170' and x['ncpu']==24 and x['particles']==512**3
assert c['checkpoint_step']==x['coarse_step'] and c['compared_step']==x['coarse_step']+1
assert 0<x['aexp']<1
print(f"{x['checkpoint_number']:05d} {x['coarse_step']} {x['aexp']:.17g} {x['data_sha256']}")
PY
)
file=$parent/output_$number/data_$number.h5
info=$parent/output_$number/info_$number.txt
test ! -L "$parent/output_$number" && test ! -L "$file"
test -f "$parent/output_$number/COMPLETE" && test -s "$file" && test -s "$info"
printf '%s  %s\n' "$digest" "$file" | sha256sum --strict --status -c -
budget=$((80*1024**3)); free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt "$budget"
cp "$gate/ramses_final3d" .
cp "$parent/physics_revisions.txt" .
cp "$gate/checkpoint.json" checkpoint.json
printf '%s\n' "$parent" > parent_path.txt
printf '%s\n' "$base/runs/dwarf_z0_1756863" > initial_parent_path.txt
printf '%s\n' "$number" > checkpoint_number.txt
ln -s "$parent/ic" ic
ln -s "$parent/output_$number" "output_$number"
for name in rar_dwarf_checkpoint dwarf_restart_replay_compare; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
env -u LD_LIBRARY_PATH "$py" -IsB - "$gate/effective.nml" <<'PY'
from pathlib import Path
import re,sys
text=Path(sys.argv[1]).read_text()
def replace(key,value):
    global text
    text,n=re.subn(r'(?m)^([ \t]*'+key+r'[ \t]*=)[ \t]*[^\n]+$',lambda m:m.group(1)+value,text)
    if n!=1: raise ValueError('Expected exactly one '+key)
replace('nstepmax','10000')
replace('aout','1.0')
Path('effective.nml').write_text(text)
PY
for setting in cosmo=.true. pic=.true. poisson=.true. hydro=.false. use_mond=.false. use_fftw=.true. \
    levelmin=9 levelmax=11 "nrestart=$((10#$number))" nstepmax=10000 noutput=1 aout=1.0 \
    match_aout=.true. tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    'nsubcycle=1,10*2' 'm_refine=11*8.' maxiter_fine=100 abort_on_mg_nonconvergence=.true. \
    ngridmax_auto=.true. npartmax_auto=.true.; do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
printf '%s\n' 'One-fluid LCDM dwarf parent continuation from a verified timeout checkpoint.' \
    "effective_namelist=$root/effective.nml nrestart=$((10#$number)) noutput=1 aout=1.0 z=0 tout=1e100" \
    'foutput=fbackup=1e9. The USR1 warning can write one recovery checkpoint before the time limit.' \
    "One final snapshot plus at most one recovery snapshot; 25.9-35 GB each, total budget_bytes=$budget free_bytes=$free." \
    "checkpoint_a=$aexp coarse_step=$step; no overwrite of the parent output." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt physics_revisions.txt checkpoint.json parent_path.txt initial_parent_path.txt \
    checkpoint_number.txt effective.nml output_policy.txt ramses_final3d *.py "$gate/artifacts.sha256" \
    "$inspection/artifacts.sha256" "$file" "$info" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
srun --mpi=pmi2 --ntasks=24 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
for marker in 'HDF5: full periodic Hilbert extent' 'HDF5 restore AMR' 'HDF5 restore particles' \
    'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'Run completed'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'ERROR:|FATAL:|Aborting|failed to converge|did not converge|NaN/Inf detected|segmentation fault|MPI_ABORT' run.log; then exit 1; fi
env -u LD_LIBRARY_PATH "$py" -sB dwarf_restart_replay_compare.py checkpoint.json "$parent/run.log" run.log > comparison.json
shopt -s nullglob
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#backups[@]}" = 0 && test "${#outputs[@]}" -ge 2 && test "${#outputs[@]}" -le 3
test -L "output_$number"
written=0; last=''
for output in "${outputs[@]}"; do
    [[ -L "$output" ]] && continue
    n=${output##*_}
    test -f "$output/COMPLETE" && test -s "$output/data_$n.h5" && test -s "$output/info_$n.txt"
    written=$((written + $(stat -c %s "$output/data_$n.h5")))
    last=$output
done
test -n "$last" && test "$written" -lt "$budget"
n=${last##*_}; final_file=$last/data_$n.h5
env -u LD_LIBRARY_PATH "$py" -sB rar_dwarf_checkpoint.py "$final_file" --ranks 24 > final.json
env -u LD_LIBRARY_PATH "$py" -IsB - final.json <<'PY'
import json,sys
x=json.load(open(sys.argv[1]))
assert abs(x['aexp']-1)<1e-8 and x['particles']==512**3
PY
printf '%s\n' "$root/$final_file" > final_snapshot_path.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 run.log comparison.json final.json final_snapshot_path.txt "$final_file" > artifacts.sha256
echo DWARF_Z0_RESUME_VERIFIED > COMPLETE
