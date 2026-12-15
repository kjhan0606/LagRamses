"""Validate zoom frame transformations and H I morphology without measured velocities."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from scipy.spatial.transform import Rotation
from ddo133_maps import radio,positions,axes,CENTER,LIGHT,INCLINATION_DEG,SkyCoord
from rar_disc_frame import angle,phase,measure,frame


def save(path,rows):
    with path.open('x') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def check():
    rng=np.random.default_rng(1757302)
    phi=2*np.pi*np.arange(128)/128
    t=np.tile(phi,3)
    a=np.repeat(np.deg2rad([82.,-87.,12.]),len(phi))
    b=np.repeat(np.deg2rad([-75.,81.,-22.]),len(phi))
    r=np.repeat([1.,2.,3.],len(phi))
    x=np.stack([r*np.cos(t),r*np.sin(t),t*0],axis=1)
    v=np.cross([0.,0.,1.],x)
    mass=1+.35*np.cos(2*(t-a))
    # Three-point Gauss-Legendre quadrature in cos(theta).
    z,w=np.polynomial.legendre.leggauss(3)
    z,w=[np.repeat(arr,len(x)) for arr in (z,w)]
    p,h,d=[np.tile(arr,3) for arr in (t,r,b)]
    s=np.sqrt(1-z*z)
    halo=h[:,None]*np.stack([s*np.cos(p),s*np.sin(p),z],axis=1)
    weights=w*(1+.15*s*s*np.cos(2*(p-d)))
    worst=0.
    for R in Rotation.random(64,random_state=rng).as_matrix():
        rows=measure(x@R.T,v@R.T+rng.normal(size=3)*100,mass,halo@R.T,
                     weights,[.5,1.5,2.5,3.5],rng.normal(size=3))
        for row,truth in zip(rows,[23.,-12.,-34.],strict=True):
            np.testing.assert_allclose([row['gas_amp'],row['halo_amp']],[.35,.15],atol=1e-11,rtol=0)
            worst=max(worst,abs(row['relative_deg']-truth))
    assert worst<1.e-9
    for vel,ref in [(0*v,[1,0,0]),(v,[0,0,1])]:
        try:
            frame(x,vel,mass,ref)
        except ValueError:
            continue
        raise AssertionError('Degenerate frame accepted')
    print('rotation_checks',64,'max_deg_error',worst)


def main(data,out):
    check()
    out.mkdir()
    root=Path(__file__).resolve().parents[1]/'results'
    with (root/'ddo133_parity_1754407/products/density.csv').open() as f:
        prior={(r['gas'],r['origin'],float(r['pa']),float(r['ring'])):
               complex(float(r['real']),float(r['imag'])) for r in csv.DictReader(f) if r['m']=='2'}
    p3=SkyCoord(*json.loads((LIGHT/'geometry.json').read_text())['p3_icrs_deg'],unit='deg')
    rows=[]; groups=[]
    for key in ('robust','natural'):
        sky,m,*_=radio(data,key)
        for origin,centre in [('p3',p3),('iorio',CENTER)]:
            for pa in (0,18,20,22):
                xy=positions(sky,centre,axes(INCLINATION_DEG,pa)).T
                r=np.hypot(*xy.T)
                for method,mass in [('signed',m),('positive',np.maximum(m,0))]:
                    spec=dict(gas=key,origin=origin,pa=pa,flux=method)
                    rings=[]; weights=[]
                    for radius in range(110,166,11):
                        use=(r>=radius-5.5)&(r<radius+5.5)
                        c=phase(xy[use],mass[use])
                        if method=='signed' and pa in (0,20):
                            np.testing.assert_allclose(c,prior.pop((key,origin,pa,radius)),atol=1e-11,rtol=0)
                        rings.append(c); weights.append(mass[use].sum())
                    combined=np.average(rings,weights=weights)
                    use=(r>=104.5)&(r<170.5)
                    np.testing.assert_allclose(combined,phase(xy[use],mass[use]),atol=1e-11)
                    offsets=[angle(c*combined.conjugate()) for c in rings]
                    for radius,c,off in zip(range(110,166,11),rings,offsets,strict=True):
                        rows.append(dict(**spec,radius=radius,amp=abs(c),axis=angle(c),offset=off))
                    groups.append(dict(**spec,amp=abs(combined),axis=angle(combined),
                                       coherence=abs(combined)/np.average(np.abs(rings),weights=weights),
                                       max_offset=max(np.abs(offsets))))
                    if pa==20 and method=='signed':
                        print(key,origin,'axis',angle(combined),'coherence',groups[-1]['coherence'],
                              'max_offset',groups[-1]['max_offset'])
    assert not prior and len(rows)==192
    save(out/'rings.csv',rows)
    save(out/'axes.csv',groups)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
