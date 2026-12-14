"""Reproduce the birth-Z incompatibility without running a galaxy calculation."""
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

REPO = Path(__file__).resolve().parents[2]
REV = "9caad93707e30ecb12ce3e29449a0a46832f3b20"
DONOR = Path("/gpfs/kjhan/RAR_QUMOND/runs/rar_native_stellar_1279399")


def source(unit):
    return subprocess.check_output(["git","show",f"{REV}:patch/lagRamses/{unit}.f90"],
                                   cwd=REPO,text=True)


def probe(nodes):
    reader = source("init_flow_fine")
    assignments = re.findall(r"(?im)^\s*(if\(cosmo\.and\.ivar==imetal[^\n!]*init_array=[^\n!]+)",reader)
    if len(assignments)!=2:
        raise ValueError("Review changed reader defaults")
    with tempfile.TemporaryDirectory() as tmp:
        files = []
        for unit in ("dust_mass_physics","stellar_enrichment_config","stellar_yield_tables",
                     "stellar_yield_interpolation"):
            file = Path(tmp)/(unit+".f90")
            file.write_text(source(unit))
            files.append(file)
        main = Path(tmp)/"probe.f90"
        main.write_text("""program probe
use stellar_yield_interpolation
implicit none
integer :: ierr, n, i
logical,parameter :: cosmo=.true., metal=.true.
integer,parameter :: ivar=6, imetal=6
real(8) :: init_array, z_ave, zl, zh, w, cases(7)
real(8),allocatable :: nodes(:)
read(*,*) n
allocate(nodes(n))
read(*,*) nodes
z_ave=1.d-3
"""+"\n".join(assignments)+"""
cases=[0.d0,init_array,minval(nodes),2.d0**(-26),1.d0/512.d0,maxval(nodes),0.04d0]
do i=1,size(cases)
  call source_metallicity_bracket(nodes,cases(i),zl,zh,w,ierr)
  print *,cases(i),ierr
enddo
end program
""")
        subprocess.run(["gfortran","-O0","-cpp","-ffree-line-length-none","-fcheck=all",
                        *files,main,"-o","probe"],cwd=tmp,check=True)
        result = subprocess.check_output(["./probe"],cwd=tmp,text=True,
                    input=str(len(nodes))+"\n"+" ".join(map(str,nodes))+"\n")
        return [(float(z),int(status)) for z,status in (line.split() for line in result.splitlines())]


class DomainTest(unittest.TestCase):
    def test_pinned_reader(self):
        rows = probe([1.e-11,1.e-4,.002,.03])
        self.assertEqual(rows[1][0],1.e-50)
        self.assertEqual([status for _,status in rows],[3,3,0,0,0,0,3])


if __name__=="__main__":
    manifest = REPO/"provenance/results/rar_native_stellar_1279381/inputs.sha256"
    paths = {"history.nml","phase0_yields.dat","snia_effective_ssp_runtime.nml"}
    records = [line for line in manifest.read_text().splitlines() if line.split()[1] in paths]
    if {line.split()[1] for line in records}!=paths:
        raise ValueError("Incomplete input manifest")
    subprocess.run(["sha256sum","-c","-"],input="\n".join(records)+"\n",cwd=DONOR,text=True,check=True)
    history = (DONOR/"history.nml").read_text()
    nodes = [float(x) for x in re.findall(r"(?m)^\s*metallicity\(\d+\)=(\S+)",history)]
    if len(nodes)!=979 or "metallicity_policy='linear_Z_cumulative_mixture'" not in history:
        raise ValueError("Unexpected source history")
    print("source",REV,"node count",len(nodes),"distinct Z",sorted(set(nodes)))
    print("birth Z, bracket status",probe(nodes))
