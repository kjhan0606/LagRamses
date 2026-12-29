#!/bin/bash
#SBATCH --job-name=rar-iv-ramp-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_ramp_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_ramp_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show iv_ramp_build.sbatch)
donor=$base/builds/bimond_rational_1767032
src=c535cd66fa31e6af35429b3d95b76e374c7e6087
file=patch/lagRamses/amr_step.jaehyun.f90
(cd "$donor"; grep -Fxq BUILD_COMPLETE COMPLETE; grep -Fxq "commit $src" revision.txt; sha256sum --strict --status -c payload.sha256)
cmp "$donor/source/$file" <(git -C "$repo" show "$src:$file")
out=$base/builds/iv_ramp_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
cp "$donor/revision.txt" donor.txt
show iv_ramp.f90 >iv_ramp.f90
show iv_account.f90 >iv_account.f90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version >compiler.txt
cmp compiler.txt "$donor/compiler.txt"
/home/kjhan/miniconda3/bin/python -I -B - "$donor" "$file" >build.log 2>&1 <<'PY'
from pathlib import Path
import shlex, subprocess, sys
donor=Path(sys.argv[1])
file=Path(sys.argv[2])
binary=donor/"source/bin"
body=(donor/"source"/file).read_text()
for line, before, clock in (("call compute_mond_phantom_density(ilevel, .false.)",True,"false"),
                            ("if(.not.qh_evolve)call newdt_fine(ilevel)",False,"true")):
    assert body.count(line)==1
    hook="call iv_disc_field(ilevel,."+clock+".)"
    body=body.replace(line,hook+"\n           "+line if before else line+"\n  "+hook)
for sign, ready in (("-", "false"), ("+", "true")):
    line="        call synchro_hydro_fine(ilevel,"+sign+"0.5*dtnew(ilevel))"
    assert body.count(line)==1
    hook="        call iv_disc_account(ilevel,."+ready+".)"
    body=body.replace(line,hook+"\n"+line)
Path(file.name).write_text(body+"\n"+Path("iv_ramp.f90").read_text()+"\n"+Path("iv_account.f90").read_text())
lines=(donor/"make.log").read_text().splitlines()
def command(s):
    line,=[row for row in lines if row.startswith('mpiifx ') and s in row]
    return shlex.split(line)
cc=command("-c ../"+str(file))
cc[cc.index("-I../patch/lagRamses")]="-I"+str(donor/"source"/file.parent)
cc.insert(1,"-I"+str(binary))
cc[cc.index("../"+str(file))]=file.name
link=command(" -o ramses_final3d ")
assert link.count("amr_step.jaehyun.o")==1
objects=[binary/o for o in link if o.endswith(".o") and o!="amr_step.jaehyun.o"]
with open("donor.sha256","x") as f:
    subprocess.run(["sha256sum",*objects,*sorted(binary.glob("*.mod")),donor/"make.log",donor/"payload.sha256"],stdout=f,check=True)
for obj in objects:
    link[link.index(obj.name)]=str(obj)
for args in (cc,link):
    print(shlex.join(args),flush=True)
    subprocess.run(args,check=True)
PY
sha256sum --strict --status -c donor.sha256
test -x ramses_final3d
grep -aFq IV_RAMP ramses_final3d
grep -aFq IV_WORK ramses_final3d
sha256sum ramses_final3d job.sbatch iv_ramp.f90 iv_account.f90 amr_step.jaehyun.f90 donor.txt donor.sha256 build.log revision.txt compiler.txt >payload.sha256
sha256sum --strict --status -c payload.sha256
echo IV_RAMP_BUILD_VERIFIED >COMPLETE
