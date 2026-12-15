"""Cross stellar reconstruction with raster placement at constant mass. No measured velocities."""
import json
from pathlib import Path
import sys
from types import SimpleNamespace
import numpy as np
from ngc1744_source import prepare
from ngc1744_forces import run as solve
from ngc1744_pattern import run
from ngc1744_rates import save, templates, encode, R, read


def main(base,beam,out):
    out.mkdir()
    grid = base/'ngc1744_centre_grids_1751504/products/fine'
    gas = base/'ngc1744_disc_1751472/measured'
    light = base/'ngc1744_light_1751170/measured'
    with np.load(light/'P3_light.npz') as z:
        p = z['origin_in_hi_disc_arcsec']
    assert np.linalg.norm(p)>0
    work = Path('work')
    # Local A is the input slot used by the annulus solver for the new map E.
    slot = work/'A'
    slot.mkdir(parents=True)
    prepare(SimpleNamespace(light=light,gas=gas,output=slot/'source',centre='HI',aligned=False,
                            stellar_mass_from='P3',config='r00_t00',fill='harmonic',aperture=199.5,
                            sky_sigma=0.,ml=.5,origin_override=p))
    solve(SimpleNamespace(source=slot/'source',output=slot/'fields',mesh=512,box_scale=1,
                          star_height=.3,gas_height=.2))
    rings,meta,checks,v = [],[],[],{}
    for c in 'ABCE':
        root,k = (work,'A') if c=='E' else (grid,c)
        m = json.loads((root/k/'source/sources.json').read_text())
        f = json.loads((root/k/'fields/report.json').read_text())
        assert m['centre']==('HI' if c in 'CE' else 'P3')
        np.testing.assert_allclose(m['origin_arcsec'],p if c in 'AE' else [0.,0.],atol=1e-10)
        masses = [m['stellar_mass_msun'],m['gas_mass_msun'],f['m200_msun']]
        if c=='A':
            reference = masses
        np.testing.assert_allclose(masses,reference,rtol=1e-11)
        x,y = m['origin_arcsec']
        meta.append(dict(case=c,light=m['centre'],x_arcsec=x,y_arcsec=y,stars=masses[0],
                         gas=masses[1],halo=masses[2],source_sha256=f['source_sha256']))
        audit,rows,_ = run(('fine',root,10,gas/'r00_t00.npz',beam,{},6),case=k,steps=96)
        checks.extend(dict(case=c,**r) for r in audit)
        rings.extend(dict(case=c,**r) for r in rows)
        for law in 'qh':
            data = [r for r in rows if r['myr']==60 and r['law']==law]
            np.testing.assert_array_equal([r['r'] for r in data],R)
            v[c,law] = np.array([[r[j] for j in ('live1','live3c','live3s')] for r in data])
    save(out/'maps.csv',meta)
    save(out/'rings.csv',rings)
    save(out/'checks.csv',checks)
    contrasts,distances = [],[]
    for law in 'qh':
        a,b,c,e = (v[i,law] for i in 'ABCE')
        for name,d in [('A-B',a-b),('E-C',e-c),('A-E',a-e),('B-C',b-c),
                       ('A-B-E+C',(a-b)-(e-c)),('A-C',a-c)]:
            contrasts.append(dict(law=law,pair=name,c1_rms=np.sqrt(np.mean(d[:,0]**2)),
                                  third_rms=np.sqrt(np.mean(d[:,1:]**2))))
    save(out/'effects.csv',contrasts)
    old = read(base/'ngc1744_limit_1759223/products/limits.csv')
    old = [r for r in old if r['case']=='B']
    for rho in (0.,np.exp(-1.)):
        C = rho**np.abs(np.subtract.outer(np.arange(6),np.arange(6)))
        q,h,_ = templates(base,C)
        for i,c in enumerate('ABC'):
            np.testing.assert_allclose(encode(v[c,'q'],C),q[i],atol=1e-10,rtol=0)
        for c in 'BE':
            for n in (12,16):
                y = encode(v[c,'q'],C)[:n]
                dq = np.linalg.norm(q[[0,2,3],:n]-y,axis=1)
                dh = np.linalg.norm(h[[0,2,3],:,:,:n]-y,axis=-1)
                if c=='B':
                    r, = [r for r in old if int(r['features'])==n and np.isclose(float(r['rho']),rho)]
                    np.testing.assert_allclose([dq.min(),dh.min()],[float(r[j]) for j in ('q_dist','h_dist')],atol=1e-10,rtol=0)
                distances.append(dict(case=c,rho=rho,n=n,q=dq.min(),halo=dh.min(),
                                      halo_minus_q=dh.min()-dq.min()))
    save(out/'distances.csv',distances)
    print('Fixed A,C,D libraries. All B distances reproduced. Six rings at 60 Myr.')
    print((out/'effects.csv').read_text(),(out/'distances.csv').read_text())


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
