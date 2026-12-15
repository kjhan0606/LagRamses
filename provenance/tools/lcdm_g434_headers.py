"""Check the staged Group 434 GRAFIC view against the effective reader namelist."""
import json
import math
from pathlib import Path
import re
import struct

from lcdm_g434_metal_layout import FIELDS, LEVELS


def check(root, *, metal=False, primordial=False, lowz=False, startup_l13=False):
    if lowz and (not metal or primordial):
        raise ValueError("Invalid low-Z layout")
    if primordial and not metal:
        raise ValueError("Primordial ICs require the metal layout")
    nml = (root/"effective.nml").read_text()
    if startup_l13 and (not primordial or re.search(r"(?im)^\s*initfile\((?![1-5]\))",nml)):
        raise ValueError("L13 startup requires primordial L8 through L12 inputs only")
    geometry = json.loads((root/"geometry_z99.json").read_text())
    if geometry["candidate_group"]!=434 or geometry["initial_redshift"]!=99:
        raise ValueError("Wrong initial conditions")
    def number(key):
        values = re.findall(r"^\s*"+key+r"\s*=\s*([^!,\s]+)",nml,re.I|re.M)
        if len(values)!=1:
            raise ValueError("Missing or repeated setting "+key)
        return float(values[0].lower().replace("d","e"))
    params = [number(k) for k in ("omega_m","omega_l","h0","omega_b")]
    if (params!=[.3149999976158142,.6850000023841858,67.36000061035156,.04930169880390167]
            or [number(k) for k in ("boxlen","levelmin","levelmax")]!=[1.,8.,13. if startup_l13 else 12.]):
        raise ValueError("Changed Group 434 cosmology or AMR range")
    levels = {}
    names = set(FIELDS)
    if metal:
        names.remove("pvar_00001")
        names.add("pvar_00013")
    if lowz:
        names.update(f"pvar_{i:05d}" for i in (1,2,3,6))
    if primordial:
        names.update(["pvar_00002","pvar_00003"])
    for level in LEVELS:
        folder = root/f"ic{level}"
        if not re.search(rf"^\s*initfile\({level-7}\)='ic{level}'\s*$",nml,re.M):
            raise ValueError("Changed IC directory mapping")
        if {p.name[3:] for p in folder.glob("ic_pvar_*")}!={x for x in names if x.startswith("pvar_")}:
            raise ValueError("Unexpected staged passive fields")
        expected = geometry["levels"][str(level)]["shape_xyz"]
        header = None
        for name in sorted(names):
            path = folder/("ic_"+name)
            with path.open("rb") as stream:
                raw = stream.read(56)
            if len(raw)!=56 or (header is not None and raw!=header):
                raise ValueError(f"Inconsistent GRAFIC header at {path}")
            header = raw
            first,nx,ny,nz,dx,x,y,z,a,om,ol,h0,ob,last = struct.unpack("<4i9fi",raw)
            if (first!=48 or last!=48 or [nx,ny,nz]!=expected or min(expected)<=0
                    or path.stat().st_size!=56+nz*(8+4*nx*ny)):
                raise ValueError(f"Unexpected field geometry at {path}")
        if ([om,ol,h0,ob]!=params or not math.isclose(a,.01,rel_tol=1e-7)
                or not math.isclose(dx*2**level,25./.6736,rel_tol=1e-7)):
            raise ValueError("Changed GRAFIC cosmology, redshift or cell size")
        start = [round(u/dx) for u in (x,y,z)]
        if any(abs(u/dx-i)>.001 or i%2 or size%2 for u,i,size in zip((x,y,z),start,expected)):
            raise ValueError("Patch not registered to parent cells")
        stop = [i+n for i,n in zip(start,expected)]
        if level==8:
            if start!=[0]*3 or stop!=[256]*3:
                raise ValueError("Incomplete periodic parent")
        else:
            parent = levels[level-1]
            if any(i<2*j or k>2*m for i,j,k,m in zip(start,parent["start"],stop,parent["stop"])):
                raise ValueError("Child volume outside parent patch")
        levels[level] = dict(start=start,stop=stop,fields=len(names),dx_mpc=dx)
    return dict(levels=levels,baryon_fraction=params[3]/params[0],metal=metal,primordial=primordial,lowz=lowz)


if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("root",type=Path)
    parser.add_argument("--metal",action="store_true")
    parser.add_argument("--primordial",action="store_true")
    parser.add_argument("--lowz",action="store_true")
    args = parser.parse_args()
    print(json.dumps(check(args.root,metal=args.metal,primordial=args.primordial,lowz=args.lowz),allow_nan=False,indent=2))
