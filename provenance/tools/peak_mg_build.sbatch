#!/bin/bash
#SBATCH --job-name=rar-mg-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_mg_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_mg_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_mg_build.sbatch")
ref=$base/builds/peak_ledger_1780698
(cd "$ref";grep -Fxq LEDGER_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
out=$base/builds/peak_mg_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp -r "$ref"/{patch,*.o} .
git -C "$repo" show "$rev:patch/lagRamses/multigrid_fine_commons.f90" > orig.f90
cmp orig.f90 "$base/builds/paired_fft_1760792/source/patch/lagRamses/multigrid_fine_commons.f90"
git -C "$repo" show "$rev:provenance/tools/peak_mg_force.f90" > probe.f90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$ref/compiler.txt"
/home/kjhan/miniconda3/bin/python -IsB - "$ref" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex,subprocess,sys
s=Path("orig.f90").read_text()
assert s.count("   iter = 0\n   err = 1.0d0")==1
s=s.replace("   real(kind=8) :: err, last_err","   integer :: accepted_cycle\n   real(kind=8) :: err, last_err",1)
s=s.replace("   iter = 0\n   err = 1.0d0","   accepted_cycle=-1\n   iter = 0\n   err = 1.0d0",1)
a=s.index("      if(err<epsilon .or. res_norm2<1d-20*rho_tot**2")
b=s.index("      ! Not converged",a)
s=s[:a]+"""      if(ilevel==14)then
         if(accepted_cycle<0.and.(err<epsilon.or.res_norm2<1d-20*rho_tot**2))accepted_cycle=iter
         if(accepted_cycle>=0.and.mod(iter-accepted_cycle,2)==0)then
            if(myid==1)write(*,'(A,2(1x,i4),4(1x,es24.16))')'PEAK_MG_RES', &
               iter,accepted_cycle,err,res_norm2,i_res_norm2,1d-20*rho_tot**2
            call peak_mg_force(ilevel,icount,(iter-accepted_cycle)/2)
            if(iter==accepted_cycle+4)exit
         end if
         if(iter>=maxiter_fine)error stop 'MG probe exceeds iteration budget'
      else
"""+s[a:b]+"      end if\n"+s[b:]
Path("mg.f90").write_text(s)
lines=[shlex.split(x) for x in (Path(sys.argv[1])/"build.log").read_text().splitlines() if x.startswith("mpiifx ")]
flags=lines[-2][:lines[-2].index("-c")]
link=lines[-1]
idx,=[i for i,x in enumerate(link) if Path(x).name=="multigrid_fine_commons.o"]
link[idx:idx+1]=["mg.o","probe.o"]
for cmd in [flags+["-c","probe.f90"],flags+["-c","mg.f90"],link]:
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
PY
grep -aFq PEAK_MG_FORCE ramses_final3d
sha256sum job.sbatch revision.txt compiler.txt build.log *.f90 *.o ramses_final3d "$ref/artifacts.sha256" > artifacts.sha256
echo MG_PROBE_BUILT > COMPLETE
