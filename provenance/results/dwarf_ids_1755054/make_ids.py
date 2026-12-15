"""One-based x-fastest GRAFIC identities for a uniform one-particle-per-cell parent."""
import json
from pathlib import Path
import struct
import sys

import numpy as np


def decode(ids, n):
    if ids.dtype.kind not in "iu" or ids.size == 0 or ids.min() < 1 or ids.max() > n**3:
        raise ValueError("ID outside one-based parent lattice")
    index = ids.astype(np.int64)-1
    return index % n, index//n % n, index//(n*n)


def write_ids(source, dest, n):
    with source.open("rb") as f:
        head = f.read(56)
    if struct.unpack("<4i", head[:16]) != (48,n,n,n) or struct.unpack("<i", head[-4:])[0] != 48:
        raise ValueError("Expected extended cubic GRAFIC header")
    size = 8*n*n
    marker = struct.pack("<i", size)
    with dest.open("xb") as f:
        f.write(head)
        for z in range(n):
            f.write(marker)
            f.write(np.arange(z*n*n+1,(z+1)*n*n+1,dtype="<i8").tobytes())
            f.write(marker)
    with dest.open("rb") as f:
        if f.read(56) != head:
            raise ValueError("Header changed")
        for z in range(n):
            if f.read(4) != marker:
                raise ValueError("Invalid leading plane marker")
            plane = np.frombuffer(f.read(size), dtype="<i8").reshape(n,n)
            if f.read(4) != marker:
                raise ValueError("Invalid trailing plane marker")
            x,y,k = decode(plane,n)
            if not ((x == np.arange(n)).all() and (y == np.arange(n)[:,None]).all() and (k == z).all()):
                raise ValueError("Lattice round trip failed")
        if f.read(1):
            raise ValueError("Trailing bytes")
    return dict(n=n,checked=n**3,bytes=dest.stat().st_size,formula="1+x+n*(y+n*z)",
                indices="zero-based x,y,z",cell_center="(index+0.5)/n")


if __name__ == "__main__":
    root = Path(sys.argv[1])
    result = write_ids(root/"ic_poscx",root/"ic_particle_ids",512)
    print(json.dumps(result,indent=2))
