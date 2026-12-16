"""Compare antisymmetric radial acceleration curvature without kinematics."""
from pathlib import Path
from itertools import product
import numpy as np
from vla_angst_metadata import read_csv,write_csv
from ngc2403_external_halo import halo_parameters,dm_v2,M_PER_KPC

root = Path('provenance/results')
support = root/'angst_support_1763907'
fields = root/'angst_field_1763987'
pairs = read_csv(support/'pairs.csv')
checks = read_csv(support/'summary.csv')
catalog = read_csv(root/'vla_angst_light_1763831/beams.csv')
fine = read_csv(fields/'fields.csv')
halos = read_csv(root/'angst_halo_1763999/halos.csv')
r = np.array([40,72,104])
phi = np.deg2rad(np.arange(360))


def bend(a):
    d = (a[...,:180]-a[...,180:])/2
    return d[...,1,:]-(d[...,0,:]+d[...,2,:])/2


def rms(x):
    return np.sqrt(np.mean(x*x,axis=-1))


def offsets(name,ml,b,g):
    tab = [a for a in fine if a['name']==name and a['ml']==ml]
    assert [int(a['arcsec']) for a in tab]==list(r)
    k = np.array([float(a['kpc']) for a in tab])/r
    np.testing.assert_allclose(k,k[0])
    t = np.arange(0,360,15)
    cosine = np.cos(phi[None,None,:]-np.deg2rad(t[:,None,None]))
    bank,labels = [],[]
    for h in halos:
        if (h['name'],h['ml'])!=(name,ml):
            continue
        ds,dc = float(h['ds']),float(h['dc'])
        m,rh,c = halo_parameters(float(tab[0]['stars']),ds,dc)
        np.testing.assert_allclose([m,c],[float(h['m200']),float(h['c200'])])
        for shift in (0,4,8):
            rad = r[None,:,None]
            s = np.sqrt(rad**2+shift**2-2*rad*shift*cosine)
            acc = dm_v2(s*k[0],m,rh,c)*1e16/(s*k[0]*M_PER_KPC)*(rad-shift*cosine)/s
            if not shift:
                np.testing.assert_allclose(bend(acc),0,atol=1e-12)
                if ds==dc==0:
                    np.testing.assert_allclose(b+acc[0],g)
                continue
            bank.extend(bend(acc))
            labels.extend((ds,dc,shift,theta) for theta in t)
    assert len(labels)==432
    return np.array(bank),labels


def test():
    # A radial monopole, constant acceleration vector and linear drift cancel.
    u = np.cos(phi)+2*np.sin(phi)
    np.testing.assert_allclose(bend(r[:,None]**2+(r[:,None]+1)*u),0,atol=2e-12)
    np.testing.assert_allclose(bend(np.array([0.,1.,0.])[:,None]*u),u[:180],atol=1e-12)


def run():
    test()
    data = {}
    for mode,num in zip(('base','wide','fine'),(1763985,1763986,1763987)):
        with np.load(root/f'angst_field_{num}/rays.npz') as src:
            np.testing.assert_array_equal(src['radii'],r)
            np.testing.assert_allclose(src['phi'],phi)
            for key in src.files:
                if key not in ('radii','phi'):
                    data[mode,key] = src[key]
    rows,summary = [],[]
    for label in ('DDO 99','DDO 190'):
        name = label.replace(' ','')
        geom, = [a for a in catalog if a['name']==label and a['weighting']=='natural'
                 and a['isophote']=='1_25p5' and a['thickness']=='0.2']
        pa = float(geom['pa_deg'])
        q = float(geom['axis'])
        sky = pa+np.rad2deg(np.arctan2(q*np.sin(phi),np.cos(phi)))
        for ml in ('0.5','0.7'):
            key = f'{name}_{ml}_0'
            b,qu,g = data['fine',key]
            np.testing.assert_allclose(bend(g),bend(b),atol=1e-12)
            shifts,labels = offsets(name,ml,b,g)
            def signal(mode,m=ml,sky_shift=0):
                a = data[mode,f'{name}_{m}_{sky_shift}']
                return bend(a[1]-a[2])
            nominal = signal('fine')
            alt = signal('fine','0.7' if ml=='0.5' else '0.5')
            for bins,phase in product((12,24),(0.,.5)):
                subset = [p for p in pairs if p['name']==label and int(p['sectors'])==bins
                          and float(p['phase'])==phase]
                assert len(subset)==bins//2
                weights = []
                for p in subset:
                    delta = (sky-float(p['pa'])+180)%360-180
                    # Half-open wedges with ties snapped at machine precision.
                    mask = np.floor(np.round(delta*bins/360+.5,10))==0
                    assert mask.sum()>0 and not (mask[:180]&mask[180:]).any()
                    weights.append((mask[:180].astype(float)-mask[180:])/mask.sum())
                W = np.stack(weights)
                np.testing.assert_array_equal((W!=0).sum(axis=0),1)
                pred = W@nominal
                other = W@alt
                base = W@signal('base')
                wide = W@signal('wide')
                sky_delta = np.max([abs(W@(signal('base','0.5',s)-signal('base','0.5')))
                                    for s in (-1,1)],axis=0)
                common = dict(name=name,ml=ml,bins=bins,phase=phase)
                for j,p in enumerate(subset):
                    rows.append(dict(**common,pa=p['pa'],projection=p['min_projection'],
                        coverage=min(float(p[k]) for k in ('stars','natural_common','robust_common')),
                        lit=p['lit'],bar=(W@bend(b))[j],qumond=(W@bend(qu))[j],diff=pred[j],
                        alt=other[j],base=base[j],wide=wide[j],sky05=sky_delta[j]))
                for cut in (.5,.75):
                    keep = np.array([int(p['lit']) and min(float(p[k]) for k in
                                     ('stars','natural_common','robust_common'))>=cut for p in subset],bool)
                    ref, = [a for a in checks if a['name']==label and int(a['sectors'])==bins
                            and float(a['phase'])==phase and float(a['cut'])==cut]
                    assert [float(p['pa']) for p,x in zip(subset,keep) if x]==list(map(float,ref['directions_deg'].split()))
                    if not keep.any():
                        continue
                    target = pred[keep]
                    err = rms(target-shifts@W[keep].T)
                    ds,dc,shift,theta = labels[err.argmin()]
                    stable = np.all(np.stack([base,wide,other])[:,keep]*target>0,axis=0)
                    summary.append(dict(**common,cut=cut,count=keep.sum(),stable=stable.sum(),
                        signal=rms(target),mesh=rms(target-base[keep]),box=rms(wide[keep]-base[keep]),
                        ml_change=rms(target-other[keep]),sky05=rms(sky_delta[keep]),
                        best_shift_rms=err.min(),ds=ds,dc=dc,shift=shift,theta=theta))
    assert len(rows)==144
    write_csv(Path('angles.csv'),rows)
    write_csv(Path('summary.csv'),summary)


if __name__=='__main__':
    assert __debug__
    run()
