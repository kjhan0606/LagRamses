"""Build one compensated, shearing octet for a synthetic fresh-seeding test."""
import hashlib
from pathlib import Path
import struct
import sys
import numpy as np

parent=(Path(sys.argv[1])/"on/effective.nml").read_bytes()
assert hashlib.sha256(parent).hexdigest()=="677411a90cedd92602e159519601557d64ea5f2d12c12caf43d29ab6f293281b"
deck=parent.decode().replace("create_sinks=.false.","create_sinks=.true.").replace(
    "m_refine=10*4.","m_refine=4.,9*100.").replace(" rAGN=0."," rAGN=0.\n r_gal=4000.\n Mseed=1.d5")
for mode in ("quiet","ledger"):
    target=Path(mode)/"effective.nml"
    assert target.read_text()==deck
    print(target.resolve())

# One L3 cell contains eight L4 children. Mean baryon density is preserved
# on both meshes. Opposite velocities in adjacent y rows give zero momentum.
d=np.full((16,16,16),(4096-8*160)/(4096-8))
peak=np.s_[6:8,6:8,6:8]
d[peak]=160.
v=np.zeros_like(d)
v[6:8,6,6:8]=100.
v[6:8,7,6:8]=-100.
assert abs(d.mean()-1)<1e-12 and (d*v).sum()==0
for n,rho,vel in ((8,d.reshape(8,2,8,2,8,2).mean((1,3,5)),np.zeros((8,8,8))),(16,d,v)):
    for field,values in (("deltab",rho-1),("velbx",vel)):
        path=Path("ic3" if n==8 else "ic4")/("ic_"+field)
        raw=path.read_bytes()
        header=struct.unpack("<4i9fi",raw[:56])
        assert header[:4]==(48,n,n,n) and header[-1]==48 and abs(header[8]-.02)<1e-7
        tag=struct.pack("<i",4*n*n)
        new=raw[:56]+b"".join(tag+p.astype("<f4").tobytes()+tag for p in values)
        assert len(new)==len(raw)
        path.write_bytes(new)
        assert path.read_bytes()==new
