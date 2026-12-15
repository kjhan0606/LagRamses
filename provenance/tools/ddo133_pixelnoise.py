"""Project independent equal-variance emitter errors through the HI map and beam."""
import json
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord
from ddo133_weights import (radio,LIGHT,axes,INCLINATION_DEG,positions,CASES,CENTER,
                           covariances,beam_weights,rays,ANGLES)
from ddo133_mode_forecast import residual

def build(directory):
    sky,flux,_,_=radio(Path(directory),"robust")
    use=flux>0
    p3=SkyCoord(*json.loads((LIGHT/"geometry.json").read_text())["p3_icrs_deg"],unit="deg")
    theta=np.arange(ANGLES)*2*np.pi/ANGLES
    basis=np.stack([func(m*theta) for m in (1,3) for func in (np.cos,np.sin)])
    L=np.einsum("ma,ij->mija",basis*2/ANGLES,np.eye(6)).reshape(24,-1)
    for i,(name,pa) in enumerate(CASES):
        rot=axes(INCLINATION_DEG,pa)
        xy=positions(sky[use],p3 if name=="p3" else CENTER,rot)
        for beam in ("robust","natural"):
            W,ok=beam_weights(xy.T,flux[use],rays(),covariances(rot)[beam],cutoff=5.)
            if not ok.all():
                raise ValueError("Missing azimuths")
            T=(W.T@L.T).T
            np.testing.assert_allclose(T.sum(axis=1),0,atol=1e-12)
            raw=T@T.T
            sd=np.sqrt(raw.diagonal())
            C=raw/np.outer(sd,sd)
            np.testing.assert_allclose(C.diagonal(),1)
            np.linalg.cholesky(C)
            print(i,beam,"max correlation",np.max(abs(C-np.eye(24))),"condition",np.linalg.cond(C))
            np.savez_compressed(f"products/noise_{i}_{beam}.npz",correlation=C,scale=sd)

def whiten(i,beam):
    path=Path("provenance/results/ddo133_joint_modes_1753940/products")
    with np.load(path/f"{i}_{beam}.npz") as z:
        a=z["transfer"]
        n=np.column_stack([a[:,:12],a@z["edge"]])
    with np.load(f"products/noise_{i}_{beam}.npz") as z:
        C=z["correlation"]
    eye=np.eye(24)
    W=np.linalg.solve(np.linalg.cholesky(C),eye)
    np.testing.assert_allclose(W@C@W.T,eye,atol=1e-10)
    x=a[:,12:]
    p=residual(W@x,W@n)
    # Compare the profiled metric against a direct GLS Schur complement.
    q=np.linalg.inv(C)
    gram=x.T@(q-q@n@np.linalg.solve(n.T@q@n,n.T@q))@x
    np.testing.assert_allclose(p.T@p,gram,atol=1e-8,rtol=1e-8)
    return p
