"""Copy LCDM gas perturbations into the baryon-only geometry, optionally replacing velocities alone."""
import sys
velocity_only = sys.argv[1:] == ["velocity_only"]
assert velocity_only or not sys.argv[1:]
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
    fields = ("ic_deltab","ic_velbx","ic_velby","ic_velbz")
    if velocity_only:
        (d/"ic_deltab").symlink_to((q/"ic_deltab").resolve(strict=True))
        fields = fields[1:]
    for name in fields:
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
    if velocity_only:
        from scipy.io import FortranFile
        row["velocity_units"]="physical peculiar km/s"
        row["bulk"]="No subtraction. Separate levels overlap. These means are not an AMR leaf sum."
        for name in fields:
            total=np.zeros((2,3))
            with FortranFile(d/"ic_deltab") as rho, FortranFile(q/name) as old, FortranFile(d/name) as new, FortranFile(d/"ic_refmap") as mask:
                streams=[rho,old,new,mask]
                for f in streams:
                    assert f.read_record("u1").tobytes()==header[4:-4]
                for _ in range(nz):
                    delta,u,v,m=[f.read_reals("<f4").astype(float) for f in streams]
                    assert all(a.size==nx*ny and np.isfinite(a).all() for a in (delta,u,v,m))
                    assert delta.min()>-1 and np.all((m==0)|(m==1))
                    for j,w in enumerate((1+delta,(1+delta)*m)):
                        total[j]+=[w.sum(),w@u,w@v]
            for key,(mass,initial,swapped) in zip(("level","marked"),total):
                row[name][key]=dict(weight=mass,original_mean=initial/mass,swapped_mean=swapped/mass) if mass else None
print(json.dumps(report,indent=2,allow_nan=False))
