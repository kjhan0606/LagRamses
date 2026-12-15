"""Synthetic LOS transfer for simultaneous m=1 and m=3 recovery."""
import sys,json
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord
from ddo133_weights import (radio, LIGHT, axes, INCLINATION_DEG, positions, CASES, CENTER,
    covariances, BEAMS, beam_weights, rays, RADII, OUTER, write_csv, ANGLES)

def harmonics(phi):
    return np.column_stack([func(m*phi) for m in (1,3) for func in (np.cos,np.sin)])

def measure(xy,flux,cov):
    W,ok=beam_weights(xy.T,flux,rays(),cov,cutoff=5.)
    if not ok.all():
        raise ValueError("Incomplete azimuth coverage")
    np.testing.assert_allclose(W@np.ones(len(flux)),1,atol=1e-12,rtol=0)
    used=np.unique(W.indices)
    W=W[:,used]
    x,y=xy[:,used]
    r=np.hypot(x,y)
    phi=np.arctan2(y,x)
    nodes=RADII[OUTER]
    # Linear interpolation of each LOS coefficient, with flat continuation.
    basis=np.column_stack([np.interp(r,nodes,v) for v in np.eye(6)])
    h=harmonics(phi)
    X=(h[:,:,None]*basis[:,None,:]).reshape(len(r),24)
    theta=np.arange(ANGLES)*2*np.pi/ANGLES
    F=harmonics(theta).T*2/ANGLES
    L=np.kron(F,np.eye(6)).reshape(4,6,ANGLES,6).transpose(0,1,3,2).reshape(24,-1)
    np.testing.assert_allclose(L@np.ones(6*ANGLES),0,atol=1e-13)
    N=np.tile(np.eye(6)[:,None,:],(1,ANGLES,1)).reshape(-1,6)
    ideal=(np.tile(harmonics(theta),(6,1))[:,:,None]*N[:,None,:]).reshape(-1,24)
    np.testing.assert_allclose(L@ideal,np.eye(24),atol=1e-13,rtol=0)
    A=L@(W@X)
    # Exercise two independent m=2 streaming phases after projection.
    v=np.sin(2*phi)*np.sin(phi)+np.cos(2*phi)*np.cos(phi)
    np.testing.assert_allclose(v,np.cos(phi),atol=1e-14)
    pattern=1+np.arange(6)/5
    test=np.zeros(24)
    test[:6]=pattern
    test[12:18]=pattern
    test[18:]=-.5*pattern
    injected=(v+np.cos(3*phi)-.5*np.sin(3*phi))*(basis@pattern)
    obs=L@(W@(injected+114.))
    np.testing.assert_allclose(A@test,obs,atol=1e-11,rtol=0)
    inv=np.linalg.inv(A)
    np.testing.assert_allclose(inv@obs,test,atol=1e-8,rtol=0)
    # Relative to equal independent unit noise in measured harmonic coefficients.
    C=inv@inv.T
    sd=np.sqrt(C.diagonal())
    corr=C/np.outer(sd,sd)
    # Unmodelled inner/outer m=1 continuation over one extra ring spacing.
    edge=np.column_stack([np.clip((nodes[0]-r)/11,0,1),np.clip((r-nodes[-1])/11,0,1)])
    guard=(h[:,:2,None]*edge[:,None,:]).reshape(len(r),4)
    bias=inv@(L@(W@guard))
    metrics=dict(flat1_to_3=max(abs(A[12:,:6]@np.ones(6))),
                 max1_to_3=np.linalg.norm(A[12:,:12],2),max3_to_1=np.linalg.norm(A[:12,12:],2),
                 condition=np.linalg.cond(A),max_sd3=max(sd[12:]),
                 corr13=np.max(abs(corr[12:,:12])),edge_to_3=np.linalg.norm(bias[12:],2))
    return metrics,A,C,bias

out=Path(sys.argv[2])
out.mkdir()
sky,signed,_,_=radio(Path(sys.argv[1]),"robust")
use=signed>0
p3=SkyCoord(*json.loads((LIGHT/"geometry.json").read_text())["p3_icrs_deg"],unit="deg")
line=np.arange(-225.,225.1,1.5)
flat=np.stack(np.meshgrid(line,line)).reshape(2,-1)
rows=[]
for i,(name,pa) in enumerate(CASES):
    rot=axes(INCLINATION_DEG,pa)
    hi=positions(sky[use],p3 if name=="p3" else CENTER,rot)
    covs=covariances(rot)
    for beam in BEAMS:
        points,flux=(rot@flat,np.ones(flat.shape[1])) if beam.startswith("flat_") else (hi,signed[use])
        m,A,C,bias=measure(points,flux,covs[beam.removeprefix("flat_")])
        np.savez_compressed(out/f"{i}_{beam}.npz",transfer=A,covariance=C,edge=bias)
        rows.append(dict(task=i,centre=name,pa=pa,beam=beam,**m))
write_csv(out/"summary.csv",rows)
for beam in BEAMS:
    group=[row for row in rows if row["beam"]==beam]
    print(beam,[(k,min(x[k] for x in group),max(x[k] for x in group)) for k in m])
