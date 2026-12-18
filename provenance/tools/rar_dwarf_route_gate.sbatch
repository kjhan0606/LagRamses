#!/bin/bash
#SBATCH --job-name=rar-dwarf-route-gate
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --cpus-per-task=1
#SBATCH --mem=384G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_route_gate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_route_gate_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full source revision}
parent=$base/runs/dwarf_z0_${2:?parent job number}
checkpoint=${3:?five-digit snapshot number}
[[ "$checkpoint" =~ ^[0-9]{5}$ ]]
test "${SLURM_NTASKS:?}" = 24
runner=provenance/tools/rar_dwarf_route_gate.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
file=$parent/output_$checkpoint/data_$checkpoint.h5
info=$parent/output_$checkpoint/info_$checkpoint.txt
test -f "$parent/output_$checkpoint/COMPLETE"
test -s "$file" && test -s "$info"
test -s "$parent/effective.nml"
grep -Fq 'IC/namelist omega_b consistent:' "$parent/run.log"
grep -Eq 'Level= +9 FFT direct solve DONE' "$parent/run.log"
grep -Eq 'n1= *512 n2= *512 n3= *512' "$parent/run.log"
(cd "$parent"; sha256sum -c --status inputs.sha256)
root=$base/runs/dwarf_route_gate_${SLURM_JOB_ID:?}
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf '%s\n' "$parent" > parent_path.txt
printf '%s\n' "$checkpoint" > checkpoint_number.txt
build=$base/builds/dwarf_route_build_${4:?build job}
(cd "$build"; grep -Fxq DWARF_RESTORE_BUILD_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256
    grep -Fxq fd43ea8eaa988e08ac51111c0665e44e9f918b6c base_revision.txt
    cmp route.patch <(git -C "$repo" show "$rev:provenance/tools/rar_dwarf_route.patch")
    cmp extent.patch <(git -C "$repo" diff 22a6671e^ 22a6671e -- patch/lagRamses/restore_hdf5.f90))
cp "$build/ramses_final3d" .
cp "$build/revision.txt" build_revision.txt
(cd "$parent"; echo 'e8a3eec8fc0b9823e6f7462a627866438623ee47b664268382c793a9f38e5b8b  ramses_final3d' | sha256sum -c --status)
cp "$parent/revisions.txt" physics_revisions.txt
ln -s "$parent/ic" ic
ln -s "$parent/output_$checkpoint" "output_$checkpoint"
git -C "$repo" show "$rev:provenance/tools/rar_dwarf_checkpoint.py" > validate.py
py=/home/kjhan/miniconda3/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
# Hash and inspect the stored checkpoint on the allocated compute node.
env -u LD_LIBRARY_PATH "$py" -B validate.py "$file" > checkpoint.json
step=$("$py" -c 'import json; print(json.load(open("checkpoint.json"))["coarse_step"])')
target=$((step+1))
number=$((10#$checkpoint))
"$py" -B - "$number" <<'PYCOUNT'
import sys,json
d=json.load(open("checkpoint.json"))
assert d["output_counter"]==int(sys.argv[1])+1 and d["schedule_counter"]==1 and d["aexp"]<1
PYCOUNT
sed -e 's/^  ngridmax=2000000$/  ngridmax=3200000/' -e 's/^  ngridtot=64000000$/  ngridtot=76800000/' \
    -e 's/^  npartmax=6000000$/  npartmax=8000000/' -e "s/^  nrestart=0$/  nrestart=$number/" -e "s/^  nstepmax=10000$/  nstepmax=$target/" \
    -e 's/^  aout=1.0$/  aout=1.1/' -e '/^  outformat=/a\  informat="hdf5"' "$parent/effective.nml" > effective.nml
for line in cosmo=.true. pic=.true. poisson=.true. hydro=.false. use_mond=.false. use_fftw=.true. levelmin=9 levelmax=11 \
    "nrestart=$number" "nstepmax=$target" noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    abort_on_mg_nonconvergence=.true. ngridmax_auto=.true. npartmax_auto=.true. ngridmax=3200000 ngridtot=76800000 npartmax=8000000 nparttot=192000000; do
    grep -Fxq "  $line" effective.nml
done
printf '%s\n' "Read and verify the runtime DMO parent checkpoint $file. Advance one coarse interval with the patched Hilbert extent and distributed 32 to 24 rank restore." \
    "noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9 nstepmax=$target effective_namelist=$root/effective.nml" \
    "No new snapshot or backup. Inputs are symlinked read-only by convention. free_bytes=$free budget_bytes=2147483648" > output_policy.txt
cat output_policy.txt
sha256sum build_revision.txt "$build/artifacts.sha256" job.sbatch revision.txt parent_path.txt checkpoint_number.txt physics_revisions.txt ramses_final3d effective.nml validate.py checkpoint.json output_policy.txt "$parent/inputs.sha256" "$file" "$info" > inputs.sha256
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
srun --mpi=pmi2 --ntasks=24 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
for marker in 'HDF5: full periodic Hilbert extent' 'VARCPU balance:' 'VARIABLE NCPU' 'HDF5 restore AMR' 'HDF5 restore particles' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'Run completed'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'ERROR:|FATAL:|Aborting|failed to converge|NaN/Inf detected|segmentation fault|MPI_ABORT' run.log; then exit 1; fi
shopt -s nullglob
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#outputs[@]}" = 1 && test "${#backups[@]}" = 0 && test -L "output_$checkpoint"
env -u LD_LIBRARY_PATH "$py" -B - "$target" <<'PY'
import re,json,sys,math
from pathlib import Path
log=Path('run.log').read_text()
routing=[r.split() for r in log.splitlines() if r.startswith("RAR_DMO_ROUTING ")]
assert [r[1] for r in routing]==["0","1"]
assert routing[0][2:4]==routing[1][2:4] and int(routing[0][2])==512**3
assert all(math.isclose(float(x),float(y),rel_tol=1e-10) for x,y in zip(routing[0][4:],routing[1][4:]))
assert "Particle redistribution done." in log
initial=json.loads(Path('checkpoint.json').read_text())
main=re.findall(r'Main step=\s*(\d+) mcons=\s*(\S+)',log)
if not main or any(abs(float(m))>1.e-8 or not math.isfinite(float(m)) for _,m in main): raise ValueError('Invalid mass conservation')
steps=[int(s) for s,_ in main]
if max(steps)!=int(sys.argv[1]): raise ValueError('Unexpected coarse restart count')
fine=re.findall(r'Fine step=.*?a=\s*(\S+)',log)
if not fine or max(map(float,fine))<=initial['aexp']: raise ValueError('No physical expansion advance after restart')
balance=float(re.search(r'VARCPU balance:.*?imbalance=\s*(\S+)',log)[1])
assert 1<=balance<1.15
parent=Path(Path('parent_path.txt').read_text().strip())
pattern=r'Main step=\s*'+str(steps[-1])+r'\s+.*?epot=\s*(\S+) ekin=\s*(\S+)'
def energy(text):
    return list(map(float,re.search(pattern,text).groups()))
ref=energy((parent/'run.log').read_text())
actual=energy(log)
assert all(math.isfinite(x) and math.isfinite(y) and math.isclose(x,y,rel_tol=.01) for x,y in zip(ref,actual))
# Check the reported expansion factor at identical coarse step, allowing
# one unit of the printed E10.3 precision.
def epoch(text):
    block=text[re.search(pattern,text).end():].split('Main step=',1)[0]
    return float(re.search(r'Fine step=.*?a=\s*(\S+)',block)[1])
a_ref=epoch((parent/'run.log').read_text())
a_restart=epoch(log)
assert abs(a_ref-a_restart)<=1.01e-4 and a_restart>initial["aexp"]
Path('gate.json').write_text(json.dumps(dict(routing=routing,reference_a=a_ref,restored_a=a_restart,max_mean_grid_ratio=balance,reference_energy=ref,restored_energy=actual,checkpoint_step=initial['coarse_step'],reported_steps=steps,maximum_logged_aexp=max(map(float,fine)),maximum_mass_error=max(abs(float(m)) for _,m in main)),indent=2)+'\n')
PY
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 checkpoint.json gate.json run.log > artifacts.sha256
echo DWARF_DMO_RESTART_GATE_VERIFIED > COMPLETE
