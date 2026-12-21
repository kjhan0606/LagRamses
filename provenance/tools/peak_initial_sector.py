"""Write one exterior directional label in the validated passive GRAFIC slot."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.io import FortranFile

N = 256
CENTER = (15,226,88)
NAMES = ("+x","-x","+y","-y","+z","-z")


def partition(z):
    """Return y,x planes; split exact direction ties and periodic antipodes."""
    offsets = [(np.arange(N)-u+N//2)%N-N//2 for u in CENTER]
    x,y=np.meshgrid(offsets[0],offsets[1])
    delta=np.array([x,y,np.full_like(x,offsets[2][z])])
    outside=(delta**2).sum(0)>12**2
    axes=abs(delta)==abs(delta).max(0)
    w=axes/axes.sum(0)*outside
    planes=[]
    for d,weight in zip(delta,w):
        for sign in (1,-1):
            side=np.where(d==-N//2,.5,sign*d>0)
            planes.append((side*weight).astype("<f4"))
    return outside, np.array(planes)


def write_label(name):
    selected=NAMES.index(name)
    total=np.zeros(6)
    count=np.zeros(6)
    inner_mass=0.
    inner_cells=0
    checksum=hashlib.sha256()
    path=Path("ic8/ic_pvar_00013")
    assert not path.exists()
    with FortranFile("ic8/ic_deltab","r") as src, FortranFile(path,"w") as target:
        header=src.read_record(np.uint8)
        assert header.size==48
        np.testing.assert_array_equal(header[:12].view("<i4"),[N]*3)
        dx,x0,y0,z0,a,om,ol,h0,ob=header[12:].view("<f4").astype(float)
        np.testing.assert_allclose([N*dx*.6736,x0,y0,z0,a,om,ol,h0,ob],
                                  [100,0,0,0,.01,.0493017,.9506983,67.36,.0493017],rtol=2e-6)
        target.write_record(header)
        for k in range(N):
            rho=1+src.read_reals("<f4").reshape(N,N).astype(float)
            assert np.isfinite(rho).all() and rho.min()>0
            exterior, planes=partition(k)
            np.testing.assert_allclose(planes.sum(0,dtype=float),exterior,atol=3.1e-8,rtol=0)
            assert planes.min()>=0 and planes.max()<=1
            count+=planes.sum((1,2),dtype=float)
            total+=(planes*rho).sum((1,2))
            inner_mass+=rho[~exterior].sum()
            inner_cells+=np.count_nonzero(~exterior)
            target.write_record(planes[selected])
            checksum.update(planes[selected].tobytes())
    with FortranFile(path,"r") as src:
        np.testing.assert_array_equal(src.read_record(np.uint8),header)
        for k in range(N):
            g=src.read_reals("<f4").reshape(N,N)
            np.testing.assert_array_equal(g,partition(k)[1][selected])
            # Check an unambiguous cell in each of the six directions.
            for j,(axis,sign) in enumerate((i,s) for i in range(3) for s in (1,-1)):
                p=list(CENTER)
                p[axis]=(p[axis]+20*sign)%N
                if p[2]==k:
                    assert g[p[1],p[0]]==int(j==selected)
    assert inner_cells==7153
    np.testing.assert_allclose(count,(N**3-inner_cells)/6,rtol=1e-9)
    scale=ob/om/N**3
    previous=json.loads(Path("sphere.json").read_text())
    np.testing.assert_allclose(inner_mass*scale,previous["predicted_mass"],rtol=1e-12)
    return dict(branch="q",sector=name,centre=CENTER,radius=12,slot=18,
                predicted_mass=total[selected]*scale,weighted_cells=dict(zip(NAMES,count)),
                initial_mass=dict(zip(NAMES,total*scale)),sphere_mass=inner_mass*scale,
                data_sha256=checksum.hexdigest())


if __name__=="__main__":
    print(json.dumps(write_label(sys.argv[1]),indent=2,allow_nan=False))
