#!/bin/bash
#SBATCH --job-name=rar-dwarf-reader
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_reader_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_reader_%j.err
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
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_dwarf_reader.sbatch")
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
root=$base/runs/dwarf_reader_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
ln -s "$ic/ics/level_009" ic
cp "$0" job.sbatch
cp "$build/bin/ramses_final3d" .
echo "$exe_hash  ramses_final3d" | sha256sum -c -
printf '%s\n' "$rev" "$source_rev" > revisions.txt
git -C "$repo" show "$rev:provenance/tools/rar_dwarf_reader.nml" > effective.nml
for item in cosmo=.true. pic=.true. poisson=.true. hydro=.false. use_mond=.false. use_fftw=.true. levelmin=9 levelmax=9 nstepmax=0 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 abort_on_mg_nonconvergence=.true. boxlen=1.0; do
    grep -Fxq "  $item" effective.nml
done
for f in ic_deltab ic_posc{x,y,z} ic_velc{x,y,z}; do test -s "ic/$f"; done
cat > output_policy.txt <<EOF
purpose=512^3 uniform one-fluid LCDM reader and initial FFT only at z=49
effective_namelist=$root/effective.nml
noutput=1 aout=1.1 (dummy future) tout=1e100 foutput=1000000000 fbackup=1000000000
requested_snapshots=0 requested_backups=0 scheduled_dump_bytes=0 total_dump_bytes=0
free_bytes_before=$free
EOF
cat output_policy.txt effective.nml
sha256sum job.sbatch effective.nml revisions.txt output_policy.txt ramses_final3d "$ic/artifacts.sha256" > inputs.sha256
export OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1
for marker in 'Run completed' 'IC/namelist omega_b consistent' 'FFTW3 CPU direct Poisson solver enabled' 'Morton hash: ALL CHECKS PASSED'; do
    grep -Fq "$marker" run.log
done
for pattern in 'Level +9 has +16777216 grids' 'n1= *512 n2= *512 n3= *512' 'npart= *134217728 ' 'Level= *9 FFT direct solve DONE' 'Main step= *1 mcons= *0.00E\+00' 'Fine step= *0 .*a= *2.000E-02'; do
    grep -E "$pattern" run.log
done
if grep -Eiq 'ERROR:|FATAL:|Aborting|failed to converge|\bNaN\b|\bInf\b|segmentation fault' run.log; then touch FAILED; exit 1; fi
test -f output_policy.txt
test ! -L output_policy.txt
for item in output_* backup_* *.h5 *.hdf5; do
    if [[ "$item" != output_policy.txt && ( -e "$item" || -L "$item" ) ]]; then
        echo "Unexpected dump or backup: $item" >&2
        exit 1
    fi
done
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 run.log > artifacts.sha256
echo DWARF_READER_VERIFIED > COMPLETE
