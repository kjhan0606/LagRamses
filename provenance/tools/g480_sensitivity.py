"""Separate changes in the L11 refinement control and paired resolution history."""
from pathlib import Path
import sys
import numpy as np
from g480_bands import bands, check
from g480_match import samples, interpolate, write


def norm(a):
    return np.linalg.norm(a)


def main(labels,low,control,high=None):
    t,x = samples(low,11)
    s,y = samples(control,11)
    np.testing.assert_array_equal(t,s)
    np.testing.assert_allclose(x[0],y[0],rtol=1e-12,atol=1e-18)
    if high:
        h,z = samples(high,12)
    with np.load(labels) as f:
        v,i = f['virial_votes'],f['inner_votes']
    rows = []
    for k,a in enumerate(t):
        if k==0 or (high and not h[0]<=a<=h[-1]):
            continue
        if high:
            fine,l,r,w = interpolate(h,z,a)
        for region,take in dict(virial_all=v==5,inner_any=i>0,full=v>=0).items():
            g = bands(x[k][take])
            d = bands(y[k][take]-x[k][take])
            if high:
                b = bands(fine[take]-x[k][take])
            for j,label in enumerate(('L8','L9-L8','L10-L9','total')):
                idx = j if j<3 else slice(None)
                u = d[idx]
                row = dict(step=k,a=a,region=region,band=label,
                           threshold_rms=norm(u)/norm(g[idx]),threshold_power=(norm(u)/norm(d))**2)
                if high:
                    q = b[idx]
                    dot = (q*u).sum()
                    np.testing.assert_allclose(norm(q-u)**2,norm(q)**2+norm(u)**2-2*dot,rtol=1e-10)
                    row.update(left=h[l],right=h[r],weight=w,
                               resolution_rms=norm(q)/norm(g[idx]),resolution_power=(norm(q)/norm(b))**2,
                               alignment=dot/(norm(q)*norm(u)) if norm(u)>0 else None,
                               control_to_fine_ratio=norm(q-u)/norm(q))
                rows.append(row)
    assert rows
    write(Path('history.csv'),rows)


if __name__=='__main__':
    check()
    main(*map(Path,sys.argv[1:]))
