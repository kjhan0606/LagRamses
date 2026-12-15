#!/bin/bash
#SBATCH --job-name=rar-dwarf-z0
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --mem=384G
#SBATCH --time=2-00:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_z0_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_z0_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions/dmo_parent_z49_n512_1754998
build=$project/build/qumond_fix_cpu_20261103
record=$base/builds/1259620
source_rev=fd43ea8eaa988e08ac51111c0665e44e9f918b6c
exe_hash=e8a3eec8fc0b9823e6f7462a627866438623ee47b664268382c793a9f38e5b8b
rev=${1:?Full script revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_dwarf_z0.sbatch")
gate=$base/runs/dwarf_mpi_1756340
grep -Fxq DWARF_MPI_VERIFIED "$gate/COMPLETE"
cmp "$gate/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/dwarf_mpi_1756340/artifacts.sha256")
(cd "$gate";sha256sum -c --status artifacts.sha256;sha256sum -c --status inputs.sha256)
reader=$base/runs/dwarf_reader_1755035
ids=$base/initial_conditions/dwarf_ids_1755054
git -C "$repo" show "$rev:provenance/tools/rar_dwarf_recheck.sh" | bash
grep -Fxq DWARF_IDS_VERIFIED "$ids/COMPLETE"
cmp "$ids/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/dwarf_ids_1755054/artifacts.sha256")
(cd "$ids"; sha256sum -c --status artifacts.sha256; sha256sum -c --status parents.sha256)
for f in ic_deltab ic_posc{x,y,z} ic_velc{x,y,z}; do test "$ids/ic/$f" -ef "$ic/ics/level_009/$f"; done
grep -Fxq DWARF_PARENT_IC_VERIFIED "$ic/COMPLETE"
grep -Fxq b3f53cd198f43b0c417ce7a0be2265165a31e18f "$ic/revision.txt"
(cd "$ic"; sha256sum -c --status artifacts.sha256)
test -f "$record/COMPLETE" && test ! -s "$record/build_tree_status.txt" || exit 1
grep -Fq "$source_rev" "$record/source.txt"
grep -Fq "$exe_hash" "$record/executable.sha256"
grep -Fq 'amr_step.jaehyun.f90' "$record/make.log"
git -C "$build" show "$source_rev:patch/lagRamses/amr_step.jaehyun.f90" | grep -F 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0'
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 103079215104
root=$base/runs/dwarf_z0_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
ln -s "$ids/ic" ic
cp "$0" job.sbatch
cp "$build/bin/ramses_final3d" .
echo "$exe_hash  ramses_final3d" | sha256sum -c -
printf '%s\n' "$rev" "$source_rev" > revisions.txt
git -C "$repo" show "$rev:provenance/tools/rar_dwarf_z0.nml" > effective.nml
for item in cosmo=.true. pic=.true. poisson=.true. hydro=.false. use_mond=.false. use_fftw=.true. levelmin=9 levelmax=11 nstepmax=10000 aexp_step_limit=0.025 ngridmax=2000000 npartmax=6000000 nremap=10 "m_refine=11*8." "nsubcycle=1,10*2" ngridtot=64000000 nparttot=192000000 maxiter_fine=100 noutput=1 match_aout=.true. aout=1.0 tout=1.0d100 foutput=1000000000 fbackup=1000000000 abort_on_mg_nonconvergence=.true. boxlen=1.0; do
    grep -Fxq "  $item" effective.nml
done
for f in ic_deltab ic_posc{x,y,z} ic_velc{x,y,z}; do test -s "ic/$f"; done
cat > output_policy.txt <<EOF
purpose=512^3 one-fluid LCDM zoom parent from z=49 to z=0
effective_namelist=$root/effective.nml
noutput=1 match_aout=true aout=1.0 z=0 tout=1e100 foutput=1000000000 fbackup=1000000000
requested_snapshots=1 requested_backups=0 estimated_dump_GiB=24 estimated_total_GiB=24 minimum_free_GiB=96
free_bytes_before=$free
EOF
cat output_policy.txt effective.nml
sha256sum job.sbatch effective.nml revisions.txt output_policy.txt ramses_final3d "$ic/artifacts.sha256" "$ids/artifacts.sha256" "$reader/inputs.sha256" "$reader/run.log" > inputs.sha256
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
srun --mpi=pmi2 --ntasks=32 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
for marker in 'Run completed' 'IC/namelist omega_b consistent' 'FFTW3 CPU direct Poisson solver enabled' 'Morton hash: ALL CHECKS PASSED'; do
    grep -Fq "$marker" run.log
done
grep -Fq 'init_part: idp set from genetIC ic_particle_ids' run.log
grep -Eq 'Level +9 has +16777216 grids' run.log
grep -Eq 'n1= *512 n2= *512 n3= *512' run.log
grep -Eq 'Level= *9 FFT direct solve DONE' run.log
grep -Eq 'FFTW3 Poisson: level= *9 .*distributed=T' run.log
grep -Eq 'Fine step= *0 .*a= *2.000E-02' run.log
if grep -Eiq 'ERROR:|FATAL:|Aborting|failed to converge|\bNaN\b|\bInf\b|segmentation fault' run.log; then touch FAILED; exit 1; fi
test -f output_00001/COMPLETE
test -s output_00001/data_00001.h5
test "$(find . -maxdepth 1 \( -name 'output_[0-9]*' -o -name 'backup_*' \) | wc -l)" -eq 1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B - <<'PY' > final.json
import json, re, math
from pathlib import Path
import h5py
import numpy as np
log = Path('run.log').read_text()
main = re.findall(r'Main step=\s*(\d+) mcons=\s*(\S+) econs=\s*(\S+)',log)
assert len(main)>12 and [int(s) for s,m,e in main]==list(range(1,len(main)+1))
assert all(math.isfinite(float(e)) and abs(float(m))<1e-8 for s,m,e in main)
path = Path('output_00001/data_00001.h5')
n = 512**3
with h5py.File(path) as f:
    a = float(np.asarray(f['header'].attrs['aexp']).item())
    assert abs(a-1)<1e-8
    p = f['particles']
    ids = p['identity'][:]
    assert ids.dtype.kind in 'iu' and ids.shape==(n,) and ids.min()==1 and ids.max()==n
    assert np.all(np.bincount(ids.astype(np.int64))[1:]==1)
    for start in range(0,n,2**20):
        sl = slice(start,start+2**20)
        assert np.all(p['mass'][sl]==1/n)
        for i in range(1,4):
            x = p[f'x_{i}'][sl]
            assert np.all((x>=0)&(x<1))
print(json.dumps(dict(aexp=a,particles=n,coarse_steps=len(main),snapshot_bytes=path.stat().st_size)))
PY
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 run.log final.json output_00001/data_00001.h5 > artifacts.sha256
echo DWARF_Z0_VERIFIED > COMPLETE
