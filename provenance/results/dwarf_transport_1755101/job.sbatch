#!/bin/bash
#SBATCH --job-name=rar-dwarf-xport
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_transport_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_transport_%j.err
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
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_dwarf_transport.sbatch")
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
root=$base/runs/dwarf_transport_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
py=/home/kjhan/miniconda3/bin/python
for tool in rar_dwarf_transport rar_dwarf_ids; do git -C "$repo" show "$rev:provenance/tools/$tool.py" > "$tool.py"; done
env -u LD_LIBRARY_PATH "$py" -B rar_dwarf_transport.py stage "$ic/ics/level_009/ic_poscx"
cp "$0" job.sbatch
cp "$build/bin/ramses_final3d" .
echo "$exe_hash  ramses_final3d" | sha256sum -c -
printf '%s\n' "$rev" "$source_rev" > revisions.txt
git -C "$repo" show "$rev:provenance/tools/rar_dwarf_transport.nml" > effective.nml
for item in cosmo=.true. pic=.true. poisson=.true. hydro=.false. use_mond=.false. use_fftw=.true. levelmin=5 levelmax=5 nstepmax=3 noutput=1 aout=0.02001 aexp_step_limit=0.025 tout=1.0d100 foutput=1000000000 fbackup=1000000000 abort_on_mg_nonconvergence=.true. boxlen=1.0; do
    grep -Fxq "  $item" effective.nml
done
for f in ic_deltab ic_posc{x,y,z} ic_velc{x,y,z}; do test -s "ic/$f"; done
cat > output_policy.txt <<EOF
purpose=32^3 manufactured DMO shear and MPI identity round trip from z=49
effective_namelist=$root/effective.nml
noutput=1 aout=0.02001 (first crossing, z about 48) tout=1e100 foutput=1000000000 fbackup=1000000000
requested_snapshots=1 requested_backups=0 estimated_bytes=6291456 total_budget_bytes=67108864
free_bytes_before=$free
EOF
cat output_policy.txt effective.nml
sha256sum *.py ic/ic_* job.sbatch effective.nml revisions.txt output_policy.txt ramses_final3d "$ic/artifacts.sha256" > inputs.sha256
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
srun --mpi=pmi2 --ntasks=2 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
for marker in 'Run completed' 'IC/namelist omega_b consistent' 'FFTW3 CPU direct Poisson solver enabled' 'Morton hash: ALL CHECKS PASSED'; do
    grep -Fq "$marker" run.log
done
grep -Fq 'init_part: idp set from genetIC ic_particle_ids' run.log
grep -Eq 'Level= *5 FFT direct solve DONE' run.log
test "$(grep -c 'npart=.*for PE=' run.log)" = 2
if grep -Eiq 'ERROR:|FATAL:|Aborting|failed to converge|\bNaN\b|\bInf\b|segmentation fault' run.log; then touch FAILED; exit 1; fi
test "$(find . -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -print)" = ./output_00001
test -f output_00001/COMPLETE
test "$(du -sb output_00001|cut -f1)" -lt 67108864
env -u LD_LIBRARY_PATH "$py" -B rar_dwarf_transport.py audit output_00001/data_00001.h5 > audit.json
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 run.log audit.json output_00001/data_00001.h5 > artifacts.sha256
echo DWARF_TRANSPORT_VERIFIED > COMPLETE
