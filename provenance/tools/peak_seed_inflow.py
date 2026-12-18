"""Decompose the fixed-site inflow contrast at the later parent epoch."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.io import FortranFile

from peak_fixed_sites import inward, N


def read(path):
    return json.loads(Path(path).read_text())


def seed(label, sites):
    v=np.empty((N,N,N,3))
    om=.315 if label=="lcdm" else .0493017
    for j,axis in enumerate("xyz"):
        with FortranFile(f"{label}/ic8/ic_velb{axis}","r") as stream:
            h=stream.read_record(np.uint8)
            assert h.size==48 and tuple(h[:12].view("<i4"))==(N,N,N)
            np.testing.assert_allclose(h[12:].view("<f4"),[100/.6736/N,0,0,0,.01,om,1-om,67.36,.0493017],
                                       rtol=2e-6,atol=0)
            for z in range(N):
                v[:,:,z,j]=stream.read_reals("<f4").reshape(N,N).T
    assert np.isfinite(v).all()
    return {f"inward_{i}_kms":inward(v,sites,i) for i in (1,2)}


def decompose(q,n,l,s):
    total=q-l
    terms=np.array([s,q-n,n-l-s])
    np.testing.assert_allclose(terms.sum(0),total,atol=1e-12,rtol=1e-13)
    norm=np.linalg.norm(total)
    assert norm>0
    proj=terms@total/norm**2
    np.testing.assert_allclose(proj.sum(),1,rtol=1e-12)
    return dict(total=total.tolist(),terms=terms.tolist(),projection=proj.tolist(),
                rms_ratio=(np.linalg.norm(terms,axis=1)/norm).tolist(),
                remainder_ratio=float(np.linalg.norm(total-s)/norm))


pair=read("resolution/measured.json")
xyz=np.asarray(pair["sites"])
assert xyz.shape==(54,3)
a=pair["a"]
q0,l0=[seed(name,xyz) for name in ("qumond","lcdm")]
example=np.arange(54.)
np.testing.assert_allclose(decompose(4*example,3*example,example,example)["projection"],[1/3]*3)
out=dict(a=a,sites=xyz.tolist(),terms=["seed","gravity_law","other_evolution"],fields={})
if sys.argv[1]=="matched":
    control=read("control/control.json")
    late=read("three/measured.json")
    assert control["sites"]==late["sites"]==pair["sites"]
    np.testing.assert_allclose([control["aexp"],late["a"]],a,atol=0,rtol=1e-11)
else:
    assert sys.argv[1]=="initial"
for key in q0:
    s=(q0[key]-l0[key])*(.01/a)
    row=out["fields"][key]=dict(seed_kms=s.tolist())
    if sys.argv[1]=="matched":
        n=np.array(control["newton"][key])
        q=n+control["contrasts"][key]["q_minus_n"]
        fields=pair["fields"][key]
        np.testing.assert_allclose(q-fields["coarse"],control["contrasts"][key]["q_minus_l"],atol=1e-12,rtol=1e-12)
        for label,l in (("coarse",fields["coarse"]),("fine",fields["fine"]),("quarter",late["fields"][key]["quarter"])):
            row[label]=decompose(q,n,np.asarray(l),s)
print(json.dumps(out,indent=2,allow_nan=False))
