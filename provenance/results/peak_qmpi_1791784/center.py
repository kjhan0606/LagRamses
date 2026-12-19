"""Translate the high-density cube and its shear by one L5 cell per axis."""
from pathlib import Path
import struct
import sys

import numpy as np


def read(path, n):
    raw = path.read_bytes()
    assert struct.unpack_from("<4i", raw) == (48,n,n,n)
    size = 4*n*n
    assert len(raw)==56+n*(size+8)
    planes = np.frombuffer(raw,dtype="<f4",offset=56).reshape(n,-1)
    assert np.all(planes[:,[0,-1]].view("<i4")==size)
    return raw[:56], planes[:,1:-1].reshape(n,n,n)


parent=Path(sys.argv[1])
for level in (3,4,5):
    folder=Path(f"ic{level}")
    folder.mkdir()
    n=2**level
    for f in (parent/folder).iterdir():
        if not f.name.startswith("ic_"):
            continue
        dest=folder/f.name
        if f.name not in {"ic_deltab","ic_velbx"}:
            dest.symlink_to(f)
            continue
        hdr,original=read(f,n)
        if f.name=="ic_deltab":
            fine=read(parent/"ic5"/f.name,32)[1].astype(float)
            assert np.all(fine[16:18,16:18,16:18]==511) and np.sum(fine==511)==8
            field=np.roll(fine,-1,axis=(0,1,2)).reshape(*(n,32//n)*3).mean((1,3,5))
            assert abs(field.mean())<1.e-7
            assert abs(field.mean()-original.mean(dtype=float))<1.e-7
        else:
            # L3 and L4 inherited zero velocities. Translate only the
            # original nonzero L5 shear. These are controlled test ICs.
            if level<5:
                assert not original.any()
            field=np.roll(original,-1,axis=(0,1,2))
        mark=struct.pack("<i",4*n*n)
        with dest.open("xb") as out:
            out.write(hdr)
            for plane in field:
                out.write(mark+plane.astype("<f4").tobytes()+mark)
        check,actual=read(dest,n)
        assert check==hdr
        np.testing.assert_array_equal(actual,field.astype("<f4"))
        print(level,f.name,actual.min(),actual.max(),actual.mean(dtype=float))
