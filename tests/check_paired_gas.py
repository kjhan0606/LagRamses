"""Validate compiled cell densities, momenta and refinement flags on both GR seeds."""
from contextlib import ExitStack
from itertools import product
from math import isclose
from pathlib import Path
import subprocess
import sys
import tempfile

from check_grafic_zoom_reader import FIELDS, HEADER, read_header, sample


def check(root,omega,lines):
    seen = set()
    with ExitStack() as stack:
        streams,headers = {},{}
        for lev,name in ((4,"base"),(5,"fine")):
            n = 2**lev
            header = HEADER.unpack(HEADER.pack(n,n,n,25/.6736/n,0,0,0,.02,omega,1-omega,67.36,.0493017))
            headers[lev] = header
            streams[lev] = [stack.enter_context((root/name/("ic_"+field)).open("rb")) for field in FIELDS]
            if any(read_header(stream)!=header for stream in streams[lev]):
                raise ValueError("Wrong paired gas header")
        for line in lines:
            if not line.startswith("PAIRED_GAS "):
                continue
            _,level,x,y,z,mask,*gas = line.split()
            lev = int(level)
            pos = tuple(map(int,(x,y,z)))
            if (lev,pos) in seen:
                raise ValueError("Duplicate gas cell")
            seen.add((lev,pos))
            h = headers[lev]
            delta,vx,vy,vz,flag = [sample(s,h[:3],*pos) for s in streams[lev]]
            expected_flag = int(lev==4 and all(6<=i<10 for i in pos))
            if flag!=expected_flag or int(mask)!=expected_flag or 1+delta<=.1:
                raise ValueError("Unexpected refinement or density floor")
            rho = (1+delta)*h[11]/h[8]
            unit = h[10]*h[3]*h[0]/h[7]
            expected = [rho,*(rho*v/unit for v in (vx,vy,vz))]
            if len(gas)!=4 or not all(isclose(float(v),e,rel_tol=2e-12,abs_tol=1e-17)
                                      for v,e in zip(gas,expected)):
                raise ValueError(f"Incorrect gas density or momentum at {lev} {pos}")
    wanted = {(lev,pos) for lev,r in ((4,range(16)),(5,range(12,20))) for pos in product(r,repeat=3)}
    if seen!=wanted:
        raise ValueError("Incomplete gas coverage")
    return len(seen)


if __name__=="__main__":
    binary = Path(sys.argv[1]).resolve(strict=True)
    for branch,omega in (("lcdm",.315),("qumond",.0493017)):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for lev,name in ((4,"base"),(5,"fine")):
                (root/name).symlink_to((Path(sys.argv[2])/branch/f"ic{lev}").resolve(strict=True))
            run = subprocess.run([binary,"4","paired-parent","paired-gas"],cwd=root,text=True,
                                 stdout=subprocess.PIPE,check=True)
            print(f"PASS {branch} {check(root,omega,run.stdout.splitlines())} gas cells")
