#!/bin/bash
#SBATCH --job-name=rar-dwarf-mpi
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_mpi_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_mpi_%j.err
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
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_dwarf_mpi.sbatch")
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
test "$free" -gt 8589934592
root=$base/runs/dwarf_mpi_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
ln -s "$ids/ic" ic
cp "$0" job.sbatch
cp "$build/bin/ramses_final3d" .
echo "$exe_hash  ramses_final3d" | sha256sum -c -
printf '%s\n' "$rev" "$source_rev" > revisions.txt
git -C "$repo" show "$rev:provenance/tools/rar_dwarf_mpi.nml" > effective.nml
for item in cosmo=.true. pic=.true. poisson=.true. hydro=.false. use_mond=.false. use_fftw=.true. levelmin=9 levelmax=11 nstepmax=12 aexp_step_limit=0.025 ngridmax=2000000 npartmax=6000000 nremap=10 "m_refine=11*8." "nsubcycle=1,10*2" ngridtot=64000000 nparttot=192000000 maxiter_fine=100 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 abort_on_mg_nonconvergence=.true. boxlen=1.0; do
    grep -Fxq "  $item" effective.nml
done
for f in ic_deltab ic_posc{x,y,z} ic_velc{x,y,z}; do test -s "ic/$f"; done
cat > output_policy.txt <<EOF
purpose=512^3 one-fluid LCDM MPI ID import and 12 coarse steps from z=49
effective_namelist=$root/effective.nml
noutput=1 aout=1.1 (dummy future) tout=1e100 foutput=1000000000 fbackup=1000000000
requested_snapshots=0 requested_backups=0 scheduled_dump_bytes=0 total_dump_bytes=0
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
test -f output_policy.txt
test ! -L output_policy.txt
for item in output_* backup_* *.h5 *.hdf5; do
    if [[ "$item" != output_policy.txt && ( -e "$item" || -L "$item" ) ]]; then
        echo "Unexpected dump or backup: $item" >&2
        exit 1
    fi
done
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B - <<'PY' > timing.json
import json, math, re, statistics
from pathlib import Path
log = Path("run.log").read_text()
parts = re.findall(r'npart=\s*(\d+)\s*/\s*(\d+)\s*for PE=\s*(\d+)',log)
assert sorted(int(i) for n,cap,i in parts) == list(range(1,33))
assert sum(int(n) for n,cap,i in parts) == 512**3
assert all(0 < int(n) < int(cap) for n,cap,i in parts)
main = re.findall(r'Main step=\s*(\d+) mcons=\s*(\S+) econs=\s*(\S+)',log)
assert [int(s) for s,m,e in main] == list(range(1,13)), main
assert all(math.isfinite(float(e)) and abs(float(m))<1.e-8 for s,m,e in main)
elapsed = [float(t) for t in re.findall(r'Time elapsed since last coarse step:\s*([\d.]+) s',log)]
assert len(elapsed)==12 and min(elapsed)>0, elapsed
print(json.dumps(dict(seconds=elapsed,median_after_first=statistics.median(elapsed[1:]),
                      max_mass_error=max(abs(float(m)) for s,m,e in main),
                      peak_initial_rank_particles=max(int(n) for n,cap,i in parts)),indent=2))
PY
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 run.log timing.json > artifacts.sha256
echo DWARF_MPI_VERIFIED > COMPLETE
