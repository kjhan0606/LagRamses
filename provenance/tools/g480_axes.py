"""Extreme axes of the trace-free force gradient in initial lattice coordinates."""
from pathlib import Path
import sys
import numpy as np
from g480_drift import read, clock, ROOT, split, check, write


def axes(a,b):
    u,p = np.linalg.eigh(a)
    v,q = np.linalg.eigh(b)
    err = np.abs(np.linalg.eigvalsh(b-a)).max(axis=1)
    assert np.all(np.abs(u-v) <= err[:,None]+1e-12*np.linalg.norm(a,axis=(1,2))[:,None])
    for j,name in [(0,'min'),(2,'max')]:
        gap = np.minimum(abs(u[:,j]-u[:,1]),abs(v[:,j]-v[:,1]))
        stable = gap>2*err
        angle = np.degrees(np.arctan2(
            np.linalg.norm(np.cross(p[:,:,j],q[:,:,j]),axis=1),
            np.abs(np.sum(p[:,:,j]*q[:,:,j],axis=1))))
        yield name,angle,stable


def test():
    a = np.diag([-2.,0.,2.])[None]
    t = np.deg2rad(12)
    r = np.array([[np.cos(t),0,np.sin(t)],[0,1,0],[-np.sin(t),0,np.cos(t)]])
    for _,angle,ok in axes(a,r@a@r.T):
        np.testing.assert_allclose(angle,12)
        assert ok.all()
    for _,angle,ok in axes(a,-a):
        np.testing.assert_allclose(angle,90)
        assert not ok.any()
    assert not list(axes(a*0,a*0))[0][2].any()


def main(low,high,n):
    t,x = read(low,n,11)
    h,y = read(high,n,12)
    ix = np.flatnonzero(clock(t,h))
    assert ix[0]==0 and len(ix)>1
    with np.load(ROOT/'g480_members_1758840/labels.npz') as f:
        regions = dict(virial_all=f['virial_votes']==5,inner_any=f['inner_votes']>0)
    rows = []
    for region,take in regions.items():
        series = {name:[] for name in ('min','max')}
        for k in ix:
            for name,angle,stable in axes(split(x[k][take])['shear'],split(y[k][take])['shear']):
                series[name].append((k,angle,stable))
        for name,epochs in series.items():
            common = np.logical_and.reduce([ok for _,_,ok in epochs])
            for k,angle,stable in epochs:
                assert np.isfinite(angle).all()
                for sample,mask in [('all',np.ones_like(common)),('resolved',stable),('fixed',common)]:
                    v = angle[mask]
                    med,p90 = np.percentile(v,[50,90]) if len(v) else (None,None)
                    rows.append(dict(region=region,axis=name,sample=sample,k=k,a11=t[k],a12=h[k],
                                     count=len(v),median_deg=med,p90_deg=p90,over30=int((v>30).sum())))
    write(Path('axes.csv'),rows)


if __name__=='__main__':
    check()
    test()
    main(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
