#!/bin/bash
#SBATCH --job-name=rar-ledger-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ledger_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ledger_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
model=${2:-lcdm}
[[ $model == lcdm || $model == qumond ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ledger_build.sbatch")
ref=$base/builds/peak_reflux_1780581
stage=$base/builds/peak_eint_stage_1779989
for d in "$ref" "$stage";do (cd "$d";sha256sum --strict --status -c artifacts.sha256);done
out=$base/builds/peak_ledger_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$ref"/{kernel.f90,interface.f90,caller.o} .
cp -r "$stage/patch" .
git -C "$repo" show "$rev:provenance/tools/peak_amr_ledger.f90" > ledger.f90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$ref/compiler.txt"
/home/kjhan/miniconda3/bin/python3 -IsB - "$ref" "$stage" "$model" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex, subprocess, sys
ref,stage=map(Path,sys.argv[1:3])
w=(ref/"wrapper.f90").read_text().split("  integer,save::seen")[0]
assert "call unsplit" not in w
w=w.replace("  implicit none","  use peak_ledger, only: ledger_faces\n  implicit none")
Path("wrapper.f90").write_text(w+"""
  call unsplit(uin,gravin,flux,tmp,dx,dy,dz,dt,ngrid,uouter)
  call ledger_faces(nint(-log(dx)/log(2.d0)),dt,dx,ngrid,flux,uin)
end subroutine
""")
s=(stage/"instrumented.f90").read_text()
s=s.replace("  use amr_commons","  use peak_ledger, only: ledger_check\n  use amr_commons",1)
s=s.replace("call peak_eint_stage(ilevel,1)","call ledger_check(ilevel)\n     call peak_eint_stage(ilevel,1)")
s=s.replace("ilevel/=8.or.levelmin/=8.or.nlevelmax/=8","ilevel<8.or.ilevel>14.or.levelmin/=8.or.nlevelmax/=15")
s=s.replace("if(son(c)/=0.or.min(uold","if(son(c)/=0)cycle\n        if(min(uold")
assert "nlevelmax/=8" not in s and s.count("call ledger_check")==1 and "if(min(uold" in s
if sys.argv[3]=="qumond":
    assert s.count("nlevelmax/=15")==1
    s=s.replace("nlevelmax/=15", "nlevelmax/=14")
    s=s.replace("call peak_eint_stage(ilevel,0)", """if(.not.qh_evolve.or..not.use_mond)error stop 'expected composite QUMOND'
     call peak_eint_stage(ilevel,0)""")
    token="call qumond_evolution_end()"
    assert s.count(token)==1
    s=s.replace(token, token+"\n  if(qh_evolve.and.ilevel==levelmin)call peak_eint_stage(ilevel,6)")
Path("instrumented.f90").write_text(s)
k,it,w,link=[shlex.split(line) for line in (ref/"build.log").read_text().splitlines() if line.startswith(("ifx ","mpiifx "))]
flags=shlex.split((stage/"build.log").read_text().splitlines()[0])
idx,=[i for i,x in enumerate(link) if Path(x).name=="amr_step.jaehyun.o"]
link[idx:idx+1]=["instrumented.o","ledger.o"]
for cmd in [k,it,w[:w.index("-c")]+["-c","ledger.f90"],w,flags,link]:
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
PY
grep -aFq AMR_LEDGER ramses_final3d
sha256sum job.sbatch revision.txt compiler.txt build.log *.f90 *.o ramses_final3d "$ref/artifacts.sha256" "$stage/artifacts.sha256" > artifacts.sha256
if [[ $model == qumond ]];then echo Q_LEDGER_BUILD_VERIFIED > COMPLETE;else echo LEDGER_BUILD_VERIFIED > COMPLETE;fi
