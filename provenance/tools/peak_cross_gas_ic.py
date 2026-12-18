"""Load LCDM baryon perturbations into the baryon-only QUMOND geometry at z=99."""
import hashlib
import json
from pathlib import Path
import struct

import numpy as np

report = {}
for level in range(8,15):
    d = Path(f"ic{level}")
    d.mkdir()
    q,l = Path("q")/d,Path("l")/d
    with open(q/"ic_deltab","rb") as f:
        header=f.read(56)
    left,nx,ny,nz,dx,x,y,z,a,om,ol,h0,ob,right=struct.unpack("<4i9fi",header)
    assert left==right==48 and om==ob
    np.testing.assert_allclose([a,om,ol,h0],[.01,.0493017,.9506983,67.36],rtol=1e-6)
    row=report[level]=dict(shape=[nx,ny,nz],a=a,dx=dx,omega_b=ob)
    for name in ("ic_deltab","ic_velbx","ic_velby","ic_velbz"):
        with open(l/name,"rb") as src,open(d/name,"xb") as out:
            h=src.read(56)
            assert h[:36]==header[:36] and h[44:]==header[44:]
            np.testing.assert_allclose(struct.unpack("<2f",h[36:44]),[.315,.685],rtol=1e-6)
            out.write(header)
            low,high=np.inf,-np.inf
            digest=hashlib.sha256()
            for _ in range(nz):
                record=src.read(nx*ny*4+8)
                assert len(record)==nx*ny*4+8
                assert record[:4]==record[-4:]==struct.pack("<i",nx*ny*4)
                plane=np.frombuffer(record,dtype="<f4",offset=4,count=nx*ny)
                assert np.isfinite(plane).all()
                low=min(low,float(plane.min()))
                high=max(high,float(plane.max()))
                digest.update(record)
                out.write(record)
            assert not src.read(1)
        if name=="ic_deltab":
            assert low>-.9
        check=hashlib.sha256()
        with open(d/name,"rb") as f:
            assert f.read(56)==header
            for block in iter(lambda:f.read(1048576),b""):
                check.update(block)
        assert check.digest()==digest.digest()
        row[name]=dict(low=low,high=high,payload=digest.hexdigest())
    for name in ("ic_pvar_00001","ic_pvar_00002","ic_pvar_00003","ic_pvar_00013","ic_pvar_00014","ic_refmap"):
        with open(q/name,"rb") as f:
            assert f.read(56)==header
        (d/name).symlink_to((q/name).absolute())
    assert len(list(d.iterdir()))==10
print(json.dumps(report,indent=2,allow_nan=False))
