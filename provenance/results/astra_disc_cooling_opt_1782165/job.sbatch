#!/bin/bash
#SBATCH --job-name=rar-disc-cool-opt
#SBATCH --partition=normal
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=3G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_disc_cooling_opt_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_disc_cooling_opt_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_disc_cooling_opt.sbatch")
build=$base/builds/peak_dual_birth_1781639
prior=$base/runs/astra_disc_cooling_1782063
root=$base/runs/astra_disc_cooling_opt_$SLURM_JOB_ID
mkdir "$root";cd "$root"
echo "$rev" >revision.txt
cp "$0" job.sbatch
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
echo "1782063 frozen cell and four-step LCDM disc, noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9, no snapshots or backups. Budget 1 GiB with 2 GiB free." > policy.txt
(cd "$prior"
 echo '01bb910ba922899a4e0ced8b288a93bc1213b6c8a0a6b257a1028cc9fb2887d1  artifacts.sha256'|sha256sum --strict --status -c -
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$build"
 sha256sum --strict --status -c objects.sha256
 cmp source/patch/cuRamses/cooling_module.f90 <(git -C "$repo" show "$(cat revision.txt):patch/cuRamses/cooling_module.f90"))
mkdir on
trap 'echo "Failed at $LINENO" >&2' ERR
cp "$prior"/on/cell.bin on/
cp "$prior"/replay.f90 .
ln -s "$base/runs/peak_disc_cdm_1781769/ic3" .
mkdir default extended
cp "$prior"/on/effective.nml default/
sed '/^ cooling_varmax=256\.$/a\ cooling_extended_iterations=.true.' default/effective.nml > extended/effective.nml
for run in default extended;do
for key in nrestart=0 nstepmax=4 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    hydro=.true. pic=.true. cosmo=.true. abort_on_mg_nonconvergence=.true. use_mond=.false. use_fftw=.true. \
    cooling=.true. cooling_method="'original'" cooling_varmax=256. metal=.false. haardt_madau=.true. eps_star=0. \
    sink=.false. rt=.false. dust_mass_enabled=.false. pressure_fix=.false.;do
    grep -Fxq " $key" "$run/effective.nml"
done
done
grep -Fxq ' cooling_extended_iterations=.true.' extended/effective.nml
for f in patch/lagRamses/{amr_parameters.jaehyun,read_hydro_params}.f90 patch/cuRamses/{cooling_module,cooling_fine.kjhan}.f90;do
    git -C "$repo" show "$rev:$f" > "${f##*/}"
done
ln -s "$build"/source/bin/*.o .
cp "$build"/source/bin/*.mod .
sha256sum on/cell.bin *.f90 default/effective.nml extended/effective.nml policy.txt job.sbatch revision.txt "$build/make.log" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1
for key in ${!RAR_@};do unset "$key";done
for f in context.o capture.o replay.o;do test ! -e "$f";done
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB - "$build" <<'PY' >build.log 2>&1
from pathlib import Path
import shlex,subprocess,sys
b=Path(sys.argv[1])
s=Path('replay.f90').read_text()
s=s.replace('  implicit none','''  use ieee_arithmetic, only: ieee_value,ieee_quiet_nan
  use amr_parameters,only: cooling_extended_iterations
  use mpi
  implicit none
  integer::rank,ierr
  logical::failed''').replace('  call get_command_argument(1,arg)','''  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  cooling_extended_iterations=.true.
  call get_command_argument(1,arg)''')
s=s.replace('  chunk=dt/dble(n)','  if(rank==0)cooling_varmax=256d0\n  chunk=dt/dble(n)')
s=s.replace('  chunk=dt/dble(n)','''  call get_command_argument(3,arg)
  if(rank==1)then
     select case(trim(arg))
     case('negative')
        temp=-1d0
     case('nan')
        temp=ieee_value(1d0,ieee_quiet_nan)
     case('stall')
        table%cool=100d0
        table%cool_prime=0d0
        cooling_varmax=1d300
     end select
  endif
  chunk=dt/dble(n)''')
s=s.replace('chunk,delta,1)','chunk,delta,1,failed)\n     if(failed)call abort_native_cooling(rank+1,5)')
s=s.replace("  write(*,'(A,1X,I0","  call MPI_Barrier(MPI_COMM_WORLD,ierr)\n  write(*,'(A,1X,I0")
s=s.replace('end program','  call MPI_Finalize(ierr)\nend program')
Path('probe.f90').write_text(s)
lines=(b/'make.log').read_text().splitlines()
def run(a):
    print(shlex.join(a),flush=True)
    subprocess.run(a,check=True)
def compile_one(name,src):
    c,=[shlex.split(x) for x in lines if x.startswith('mpiifx ') and x.endswith(' -o '+name+'.o')]
    out='opt_'+name+'.o'
    assert not Path(out).is_symlink() and not Path(out).exists()
    run(c[:c.index('-c')]+['-I'+str(b/'source/patch/lagRamses'),'-I'+str(b/'source/patch/cuRamses'),'-c',src,'-o',out])
    return out
link,=[shlex.split(x) for x in lines if x.startswith('mpiifx ') and ' -o ramses_final3d ' in x]
objs={n+'.o':compile_one(n,n+'.f90') for n in ('amr_parameters.jaehyun','cooling_module','cooling_fine.kjhan','read_hydro_params')}
assert set(objs)<=set(link)
run([objs.get(x,x) for x in link])
objs.update({'ramses.o':compile_one('ramses','probe.f90'),'ramses_final3d':'probe'})
run([objs.get(x,x) for x in link])
PY
for run in default extended;do
 (cd "$run"
  rc=0
  srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores ../ramses_final3d effective.nml </dev/null >run.log 2>&1 || rc=$?
  echo "$rc" >status
  test -z "$(find . -maxdepth 1 \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
  if [[ $run == default ]];then
      test "$rc" != 0
      grep -Eq 'Too many iterations in solve_cooling +501 +1' run.log
      grep -Fq 'FATAL: solve_cooling failure on CPU 1 level 5' run.log
      diff <(grep -E '(Main|Fine) step=' run.log) <(grep -E '(Main|Fine) step=' "$prior/on/run.log")
  else
      test "$rc" = 0
      grep -Fq 'Native solve_cooling iteration limit = 1024' run.log
      grep -Fq 'Run completed' run.log
      grep -Eq '^\[RAR_COOLING_EXTENDED\] cpu=1 level=5 step=3 cells_above_500=[1-9]' run.log
      diff <(grep -E '(Main|Fine) step=' run.log) <(grep -E '(Main|Fine) step=' "$base/runs/astra_disc_cooling_opt_1782144/extended/run.log")
      if grep -Eiq 'FATAL:|ERROR:|Too many iterations|failed to converge|NaN/Inf' run.log;then exit 1;fi
  fi)
done
srun --mpi=pmi2 --ntasks=2 --cpu-bind=cores ./probe 1 256 >positive.log 2>&1
test "$(grep -Ec '^FINISHED 1 .*7.95340725549069[0-9]+E\+003' positive.log)" = 2
rc=0
srun --mpi=pmi2 --ntasks=2 --cpu-bind=cores ./probe 1 1024 >negative.log 2>&1 || rc=$?
echo "$rc" > negative.status
test "$rc" != 0
grep -Eq 'Too many iterations in solve_cooling +1025 +1' negative.log
grep -Fq 'FATAL: solve_cooling failure on CPU 2 level 5' negative.log
if grep -q FINISHED negative.log;then exit 1;fi
for mode in negative nan stall;do
 rc=0
 srun --mpi=pmi2 --ntasks=2 --cpu-bind=cores ./probe 1 256 "$mode" >"reject_$mode.log" 2>&1 || rc=$?
 echo "$rc" >"reject_$mode.status"
 test "$rc" != 0
 if [[ $mode == stall ]];then
    grep -Fq 'invalid update or stalled clock' "reject_$mode.log"
 else
    grep -Fq 'invalid input' "reject_$mode.log"
 fi
 grep -Fq 'FATAL: solve_cooling failure on CPU 2 level 5' "reject_$mode.log"
 if grep -q FINISHED "reject_$mode.log";then exit 1;fi
done
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 1073741824
sha256sum inputs.sha256 probe.f90 build.log ramses_final3d probe {default,extended}/{run.log,status} positive.log negative.log negative.status reject_* > artifacts.sha256
echo DISC_COOLING_OPT_IN_AND_MPI_FAILURE_VERIFIED > COMPLETE
