"""Initial metallicity coverage only. Evolved stellar birth Z still needs runtime checks."""
import re
import struct
import sys
from pathlib import Path
from math import isfinite

import numpy as np


def bounds(history):
    text=history.read_text()
    n=re.findall(r"(?m)^\s*node_count=(\d+)\s*$",text)
    rows=re.findall(r"(?m)^\s*metallicity\((\d+)\)=(\S+)",text)
    if (len(n)!=1 or not rows or int(n[0])!=len(rows) or
        [int(i) for i,_ in rows]!=list(range(1,len(rows)+1)) or
        "metallicity_policy='linear_Z_cumulative_mixture'" not in text):
        raise ValueError("Incomplete or incompatible SSP history")
    nodes=[float(z) for _,z in rows]
    if not all(isfinite(z) and 0<=z<=1 for z in nodes):
        raise ValueError("Invalid SSP metallicity")
    return min(nodes),max(nodes)


def limits(folder):
    path=folder/"ic_pvar_00001"
    # Missing total metals in the pinned cosmological reader.
    if not path.exists():
        if path.is_symlink():
            raise ValueError("Broken metallicity link")
        return 1.e-50,1.e-50
    with path.open("rb") as f, (folder/"ic_deltab").open("rb") as gas:
        header=f.read(56)
        if len(header)!=56 or header!=gas.read(56):
            raise ValueError("Misaligned GRAFIC metallicity")
        marker,x,y,z=struct.unpack_from("<4i",header)
        if marker!=48 or header[-4:]!=header[:4] or min(x,y,z)<1 or path.stat().st_size!=56+z*(8+4*x*y):
            raise ValueError("Invalid GRAFIC metallicity header or size")
        tag=struct.pack("<i",4*x*y)
        low,high=float("inf"),-float("inf")
        for _ in range(z):
            if f.read(4)!=tag:
                raise ValueError("Missing metallicity plane")
            plane=np.frombuffer(f.read(4*x*y),dtype="<f4")
            if f.read(4)!=tag or not np.isfinite(plane).all():
                raise ValueError("Invalid metallicity plane")
            low,high=min(low,float(plane.min())),max(high,float(plane.max()))
    return low,high


def preflight(root):
    text=(root/"effective.nml").read_text()
    path,=re.findall(r"high_mass_history_path='([^']+)'",text)
    low,high=bounds(root/path)
    inputs=re.findall(r"(?m)^\s*initfile\((\d+)\)='([^']+)'",text)
    if not inputs or [int(i) for i,_ in inputs]!=list(range(1,len(inputs)+1)):
        raise ValueError("Expected consecutive GRAFIC inputs")
    for _,name in inputs:
        folder=root/name
        if not (folder/"ic_deltab").is_file():
            raise ValueError("Missing GRAFIC input")
        a,b=limits(folder)
        if a<low or b>high:
            raise ValueError(f"{name} initial Z [{a},{b}] outside SSP [{low},{high}]")
        print(folder.resolve(),a,b,low,high)


if __name__=="__main__":
    for folder in sys.argv[1:]:
        preflight(Path(folder))
