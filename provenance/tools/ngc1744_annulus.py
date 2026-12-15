"""NGC 1744 gas response to the fixed, even part of each resolved field."""
from pathlib import Path
import sys
import csv
import json
import numpy as np
from scipy.ndimage import map_coordinates
from ngc1744_harmonics import save, gas_pair, beam_weights, covariance, RADII, KPC_PER_ARCSEC as K
from ngc1744_beam_transfer import dm_v2, M_PER_KPC
from rar_annulus import evolve, CS

S = np.sin(np.deg2rad(62))
R = np.arange(120.,201.,16.)
np.testing.assert_allclose(R*K,RADII[7:])


def profile(p, flux):
    edges = np.arange(32.,305.,8.)
    mass = np.histogram(np.linalg.norm(p,axis=1),edges,weights=flux)[0]
    assert np.all(mass>0)
    y = np.log(mass/np.diff(edges**2))
    def f(a):
        x = (edges[:-1]+4-a)/16
        w = np.exp(-x*x/2)
        w /= w.sum(1,keepdims=True)
        z = w@y[:,None]
        return np.exp(z-y.mean()), -a/16*(w*x*(y-z)).sum(1,keepdims=True)
    return f


def forces(plane, report, a):
    t = np.arange(512)*np.pi/256
    x,y = np.cos(t),np.sin(t)
    n = report['mesh']
    idx = a[:,None]*K*np.stack((x,y))[:,None,:]*n/report['box_kpc']+(n-1)/2
    gx,gy = np.stack([map_coordinates(v,idx,order=1,cval=np.nan) for v in plane])*M_PER_KPC/1e6
    g = np.stack((gx*x+gy*y,gy*x-gx*y))
    return -g[0].mean(1),{m:2*(g*np.exp(-1j*m*t)).mean(2) for m in (2,4)}


def main(sky,tracer,beam,old,out):
    out.mkdir()
    label = 'harmonic_zero_A'
    root = sky/'harmonic_zero/A'
    report = json.loads((root/'fields/report.json').read_text())
    gas_pair(root/'source/sources.json',tracer,report)
    with np.load(tracer) as z:
        points = np.column_stack((z['major_arcsec'],z['minor_arcsec']))
        flux = z['hi_msun']
    f = profile(points,flux)
    cov = {m['configuration']:covariance(m) for m in json.loads(beam.read_text())['maps']}
    phi = np.arange(64)*np.pi/32
    targets = R[:,None,None]*np.stack((np.cos(phi),np.sin(phi)),1)
    W,ok = beam_weights(points,flux,targets,cov['r10_t00']-cov['r00_t00'])
    assert ok.all()
    rr = np.linalg.norm(points,axis=1)
    use = (rr>=64)&(rr<=256)
    norm = W@use.astype(float)
    print('minimum weight retained',norm.min())
    assert norm.min()>.995
    W = W[:,use]
    rr = rr[use]
    angle = np.arctan2(points[use,1],points[use,0])
    F = np.stack((np.cos(phi),np.cos(3*phi),np.sin(3*phi)))/32
    X = np.column_stack((np.ones(6),R-R.mean()))
    def scaled(q,h):
        return h*np.exp(X@np.linalg.lstsq(X,np.log(q[:,0]/h[:,0]),rcond=None)[0])[:,None]
    with old.open() as stream:
        orig = [v for v in csv.DictReader(stream) if v['setting']==label]
    def frozen(law):
        return np.array([[float(v[k]) for k in ('C1','C3','S3')] for v in orig if v['law']==law])
    cold = frozen('qumond')-scaled(frozen('qumond'),frozen('nfw'))
    target = cold[:,1:].ravel()
    def rms(v):
        return np.linalg.norm(v)/np.sqrt(12)
    print('cold scaled',rms(target))
    rows,checks,stats = [],[],[]
    tracks = {}
    for da,n,steps in [(4,64,24),(2,128,48),(1,256,96)]:
        a = np.arange(64.,257.,da)
        idx = np.stack(((rr-64)/da,1+np.mod(angle,2*np.pi)*n/(2*np.pi)))
        def project(u,v):
            ur,vt = [map_coordinates(np.pad(b,((0,0),(1,1)),mode='wrap'),idx,order=1,cval=np.nan) for b in (u,v)]
            los = S*(ur*np.sin(angle)+vt*np.cos(angle))
            return ((W@los)/norm).reshape(6,64)@F.T
        for law,key in [('qumond','resolved_qumond'),('nfw','resolved_newton')]:
            with np.load(root/'fields/planes.npz') as z:
                mono,force = forces(z[key],report,a)
            halo = (np.zeros_like(a) if law=='qumond' else
                    dm_v2(a*K,report['m200_msun'],report['r200_kpc'],report['c200']))
            v = np.sqrt(mono*a*K+halo-CS**2*f(a[:,None])[1][:,0])
            v0 = np.broadcast_to(v[:,None],(len(a),n))
            tracks[da,law,0] = project(np.zeros_like(v0),v0)
            for amp in (0.,1.):
                for fit,audit in evolve(a,n,mono,force,halo,f,amp,9 if amp else 1,True,
                        min_steps=steps,projector=project,KPC=K,SINE=S,RINGS=R):
                    assert np.isfinite(fit).all()
                    checks.append(dict(da=da,law=law,amp=amp,**audit))
                    if not amp:
                        np.testing.assert_allclose(fit,tracks[da,law,0],rtol=0,atol=1e-10)
                        continue
                    tracks[da,law,audit['myr']] = fit
        for age in range(0,91,10):
            q,h = (tracks[da,m,age] for m in ('qumond','nfw'))
            for i,r in enumerate(R):
                rows.append(dict(da=da,myr=age,arcsec=r,q1=q[i,0],qc=q[i,1],qs=q[i,2],
                                 h1=h[i,0],hc=h[i,1],hs=h[i,2]))
            gap = q-scaled(q,h)
            delta = (h-tracks[da,'nfw',0])[:,1:].ravel()
            def err(m):
                return rms((tracks[da,m,age]-tracks[2*da,m,age])[:,1:]) if da<4 else None
            stats.append(dict(da=da,myr=age,third=rms(gap[:,1:]),shape=rms(gap[:,0]),
                              nfw_response=rms(delta),fraction=target@delta/(target@target),
                              remaining=rms(target-delta),q_change=err('qumond'),h_change=err('nfw')))
            if age%30==0:
                print(stats[-1])
    save(out/'checks.csv',checks)
    save(out/'rings.csv',rows)
    save(out/'summary.csv',stats)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
