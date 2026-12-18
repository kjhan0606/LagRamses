#!/bin/bash
#SBATCH --job-name=rar-astra-live-b
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_amr_live_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_amr_live_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_amr_live_build.sbatch")
ref=$base/builds/peak_eint_stage_1779989
test=$base/builds/peak_reflux_1780581
for d in "$ref" "$test";do (cd "$d";sha256sum --strict --status -c artifacts.sha256);done
cmp "$ref/hydro.f90" <(git -C "$repo" show dc1f2173:patch/cuRamses/godunov_fine.kjhan.f90)
out=$base/builds/astra_amr_live_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$test"/{kernel,interface}.f90 .
mkdir -p patch/lagRamses
cp "$ref"/patch/lagRamses/{amr_index.h,bimond_rational.f90} patch/lagRamses/
for f in probe.f90 faces.inc checks.inc;do git -C "$repo" show "$rev:provenance/tools/astra_amr_live_$f" > "$f";done
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$ref/compiler.txt"
/home/kjhan/miniconda3/bin/python3 -IsB - "$ref" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex,subprocess,sys
ref=Path(sys.argv[1])
flags,link=map(shlex.split,(ref/'build.log').read_text().splitlines()[:2])
s=(ref/'original.f90').read_text()
h=(ref/'hydro.f90').read_text()
def replace(s,a,b):
    assert s.count(a)==1,a
    return s.replace(a,b)
s=replace(s,'recursive subroutine amr_step(ilevel,icount)','recursive subroutine amr_step(ilevel,icount)\n  use astra_live')
for token,before,after in [('call godunov_fine(ilevel)','if(ilevel==14)call live_select()','call live_check(ilevel,0)'),
    ('call set_uold(ilevel)','call live_check(ilevel,1)','call live_check(ilevel,2)'),
    ("call diag_check_eint('godunov+sync',ilevel)",'','call live_check(ilevel,3)')]:
    s=replace(s,token,'\n     '.join([before,token,after]))
Path('step.f90').write_text(s)
h=replace(h,'call add_gravity_source_terms(ilevel)','call peak_work_kick(ilevel)')
k=(ref/'probe.inc').read_text().split('\nsubroutine peak_work_kick(ilevel)')[1]
k=replace(k,'ilevel/=8.or.levelmin/=8.or.nlevelmax/=8','ilevel<8.or.ilevel>14.or.levelmin/=8')
k=replace(k,'son(c)/=0.or.min','min')
i=h.index('\nsubroutine godfine1(ilevel, jgrid, mgrid, sbuf)')
j=h.index('end subroutine godfine1',i)
g=h[i:j]
g=replace(g,'  use amr_commons','  use astra_live\n  use amr_commons')
g=replace(g,'  implicit none','  implicit none\n  real(dp)::raw(nvector,0:3,0:3,0:3,18)')
g=replace(g,'  ! Compute flux using second-order Godunov method','  raw(:ngrid,:,:,:,:)=uloc(:ngrid,0:3,0:3,0:3,:)')
g=replace(g,'  ! Conservative update at level ilevel\n','  call live_faces(ilevel,ngrid,ind_grid,raw,gloc,ok,flux)\n')
Path('candidate.f90').write_text(h[:i]+g+h[j:]+'\nsubroutine peak_work_kick(ilevel)'+k)
idx,=[i for i,x in enumerate(link) if Path(x).name=='godunov_fine.kjhan.o']
link[idx:idx+1]=['candidate.o','probe.o','kernel.o','interface.o']
link[link.index('instrumented.o')]='step.o'
for name in ['kernel','interface','probe','candidate','step',None]:
    cmd=flags[:flags.index('-c')]+['-fp-model','strict','-c',name+'.f90'] if name else link
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
PY
sha256sum job.sbatch revision.txt compiler.txt build.log *.f90 *.inc *.o patch/lagRamses/* ramses_final3d "$ref/artifacts.sha256" "$test/artifacts.sha256" > artifacts.sha256
echo ASTRA_LIVE_BUILD_VERIFIED > COMPLETE
