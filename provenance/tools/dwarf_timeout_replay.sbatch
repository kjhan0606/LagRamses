#!/bin/bash
#SBATCH --job-name=rar-dwarf-timeout-replay
#SBATCH --partition=normal
#SBATCH --ntasks=24
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_timeout_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_timeout_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
inspection=$base/analysis/dwarf_timeout_checkpoint_1779176
parent=$base/runs/dwarf_z0_resume_1774170
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dwarf_timeout_replay.sbatch")
test "${SLURM_NTASKS:?}" = 24
(cd "$inspection"; sha256sum --strict --status -c artifacts.sha256)
root=$base/runs/dwarf_timeout_replay_${SLURM_JOB_ID:?}
mkdir "$root"; cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
if grep -Fxq DWARF_PARENT_COMPLETED_NO_TIMEOUT "$inspection/COMPLETE"; then
    printf '%s\n' 'The parent completed at z=0; a timeout replay is not needed.' > output_policy.txt
    sha256sum job.sbatch revision.txt output_policy.txt > artifacts.sha256
    echo DWARF_TIMEOUT_REPLAY_NOT_NEEDED > COMPLETE
    exit 0
fi
grep -Fxq DWARF_TIMEOUT_CHECKPOINT_INVENTORY_VERIFIED "$inspection/COMPLETE"
(cd "$inspection"; sha256sum --strict --status -c inputs.sha256)
test "$(cat "$inspection/parent_state.txt")" = TIMEOUT
py=/home/kjhan/miniconda3/bin/python
read -r number step aexp digest < <(env -u LD_LIBRARY_PATH "$py" -IsB - "$inspection/inspection.json" <<'PY'
import json,sys
x=json.load(open(sys.argv[1]))
assert x['parent_job']=='1774170' and x['ncpu']==24 and x['particles']==512**3
assert not x['restart_validated'] and 0<x['aexp']<1
print(f"{x['checkpoint_number']:05d} {x['coarse_step']} {x['aexp']:.17g} {x['data_sha256']}")
PY
)
file=$parent/output_$number/data_$number.h5
info=$parent/output_$number/info_$number.txt
test -f "$parent/output_$number/COMPLETE" && test -s "$file" && test -s "$info"
test ! -L "$parent/output_$number" && test ! -L "$file"
printf '%s  %s\n' "$digest" "$file" | sha256sum --strict --status -c -
(cd "$parent"; sha256sum --strict --status -c inputs.sha256)
cmp "$parent/ramses_final3d" "$base/builds/dwarf_route_build_1774119/ramses_final3d"
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
cp "$parent/ramses_final3d" .
cp "$inspection/inspection.json" checkpoint.json
ln -s "$parent/ic" ic
ln -s "$parent/output_$number" "output_$number"
git -C "$repo" show "$rev:provenance/tools/dwarf_restart_replay_compare.py" > compare.py
target=$((step+1))
env -u LD_LIBRARY_PATH "$py" -IsB - "$parent/effective.nml" "$number" "$target" <<'PY'
from pathlib import Path
import re,sys
text=Path(sys.argv[1]).read_text()
def replace(key,value):
    global text
    text,n=re.subn(r'(?m)^([ \t]*'+key+r'[ \t]*=)[ \t]*[^\n]+$',lambda m:m.group(1)+value,text)
    if n!=1: raise ValueError('Expected exactly one '+key)
replace('nrestart',str(int(sys.argv[2])))
replace('nstepmax',sys.argv[3])
replace('aout','1.1')
Path('effective.nml').write_text(text)
PY
for setting in cosmo=.true. pic=.true. poisson=.true. hydro=.false. use_mond=.false. use_fftw=.true. \
    levelmin=9 levelmax=11 "nrestart=$((10#$number))" "nstepmax=$target" noutput=1 aout=1.1 \
    tout=1.0d100 foutput=1000000000 fbackup=1000000000 abort_on_mg_nonconvergence=.true. \
    ngridmax_auto=.true. npartmax_auto=.true.; do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
printf '%s\n' 'One-step DMO replay from a verified timeout checkpoint. No new snapshots or backups.' \
  "effective_namelist=$root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9" \
  "checkpoint_a=$aexp coarse_step=$step target_step=$target free_bytes=$free" > output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt compare.py checkpoint.json ramses_final3d \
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
shopt -s nullglob
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#outputs[@]}" = 1 && test -L "output_$number" && test "${#backups[@]}" = 0
env -u LD_LIBRARY_PATH "$py" -sB compare.py checkpoint.json "$parent/run.log" run.log > comparison.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 run.log comparison.json > artifacts.sha256
echo DWARF_TIMEOUT_REPLAY_VERIFIED > COMPLETE
