"""NGC 1744 cold LOS forecast. Never read velocity data."""
import csv
import json
import sys
from pathlib import Path
import numpy as np
from ngc1744_beam_transfer import velocities, gas_pair
from ngc1744_beam_null import beam_weights, covariance, RADII, KPC_PER_ARCSEC
from ngc1744_rar import empirical_rar


def save(file, rows):
    with file.open('x') as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def main(sky, tracer, beam, out):
    out.mkdir()
    meta = json.loads(beam.read_text())['maps']
    beams = {m['configuration']: covariance(m) for m in meta}
    with np.load(tracer) as x:
        points = np.column_stack((x['major_arcsec'], x['minor_arcsec']))
        flux = x['hi_msun']
    phi = np.arange(64)*np.pi/32
    unit = np.stack((np.cos(phi), np.sin(phi)), axis=-1)
    targets = RADII[:, None, None]/KPC_PER_ARCSEC*unit
    W, covered = beam_weights(points, flux, targets, beams['r10_t00']-beams['r00_t00'])
    radius = np.linalg.norm(points, axis=1)
    los = []
    labels = []
    for fill in ['harmonic', 'mean']:
        for shift in ['minus', 'zero', 'plus']:
            for case in 'ABCD':
                root = sky/f'{fill}_{shift}'/case
                report = json.loads((root/'fields/report.json').read_text())
                gas_pair(root/'source/sources.json', tracer, report)
                with np.load(root/'fields/planes.npz') as planes:
                    v, _, g = velocities(points, planes, 'resolved', report, with_baryons=True)
                ok = (radius > 0) & np.isfinite(g) & (g > 0)
                s = np.full_like(radius, np.nan)
                s[ok] = (np.sin(np.deg2rad(62))*points[ok,0]/radius[ok]
                         *np.sqrt(empirical_rar(g[ok])*radius[ok]*KPC_PER_ARCSEC*3.085677581491367e19)/1000)
                for name, speed in [('qumond',v['qumond']), ('nfw',v['nfw']), ('empirical',s)]:
                    good = np.isfinite(speed)
                    y = W @ np.where(good,speed,0.)
                    y[(~covered) | ((W @ (~good).astype(float))>0)] = np.nan
                    los.append(y.reshape(-1,64))
                    labels.append((fill,shift,case,name))
    assert len(los)==72
    los = np.stack(los)
    common = np.isfinite(los).all(axis=0)
    common &= np.roll(common,32,axis=1)
    design = np.column_stack([np.ones(64), unit, np.cos(3*phi), np.sin(3*phi),
                              np.cos(2*phi), np.sin(2*phi)])
    rings, rows, fits, keep = [], [], [], []
    for i,mask in enumerate(common):
        A = design[mask]
        cond = np.linalg.cond(A) if mask.sum()>=7 else np.inf
        use = mask.sum()>=48 and cond<=5
        rings.append(dict(index=i,kpc=RADII[i],common=mask.sum(),condition=cond,use=use,
                          mask=''.join(str(int(k)) for k in mask)))
        if not use:
            continue
        fit = np.linalg.lstsq(A,los[:,i,mask].T,rcond=None)[0].T
        np.testing.assert_allclose(np.linalg.pinv(A)@A,np.eye(7),atol=1e-12)
        assert np.all(fit[:,1]>0)
        keep.append(i)
        fits.append(fit)
        for label,f in zip(labels,fit):
            rows.append(dict(setting='_'.join(label[:3]),law=label[3],index=i,
                             C1=f[1],C3=f[3],S3=f[4]))
    print('common counts',common.sum(1),'kept',keep)
    save(out/'coverage.csv',rings)
    if rows:
        save(out/'fits.csv',rows)
    if len(keep)<3:
        print('Insufficient common coverage')
        return
    data = np.stack(fits,axis=1).reshape(24,3,len(keep),7)
    r = RADII[keep]
    X = np.column_stack((np.ones_like(r),r-r.mean()))
    # Nonuniform second differences remove any affine log-speed trend.
    D = np.diff(np.diff(np.eye(len(r)),axis=0)/np.diff(r)[:,None],axis=0)
    P = np.eye(len(r))-X@np.linalg.pinv(X)
    np.testing.assert_allclose(P,np.linalg.pinv(D)@D,atol=1e-12)
    gaps = []
    for j,name in [(1,'nfw'),(2,'empirical')]:
        for a,b in np.ndindex(24,24):
            q,h = data[a,0],data[b,j]
            z = np.log(q[:,1]/h[:,1])
            trend = X@np.linalg.lstsq(X,z,rcond=None)[0]
            shape = q[:,1]-h[:,1]*np.exp(trend)
            np.testing.assert_allclose(P@z,np.log(q[:,1]/(h[:,1]*np.exp(trend))),atol=1e-12)
            third = q[:,3:5]-h[:,3:5]
            # LOS RMS over uniform azimuth, independent of the fit mask.
            c1 = np.mean((q[:,1]-h[:,1])**2)/2
            bend = np.mean(shape**2)/2
            m3 = np.mean(np.sum(third**2,axis=1))/2
            total = shape[:,None]*unit[:,0]+third@design[:,3:5].T
            np.testing.assert_allclose(np.mean(total**2),bend+m3,atol=1e-12)
            gaps.append(dict(control=name,q='_'.join(labels[3*a][:3]),h='_'.join(labels[3*b][:3]),
                             full=c1**.5,shape=bend**.5,third=m3**.5,combined=(bend+m3)**.5))
        for paired in (True,False):
            group = [v for v in gaps if v['control']==name and (not paired or v['q']==v['h'])]
            assert len(group)==(24 if paired else 576)
            for k in ('full','shape','third','combined'):
                print(name, 'paired' if paired else 'crossed', k,
                      np.percentile([v[k] for v in group],[0,50,100]))
    save(out/'gaps.csv',gaps)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
