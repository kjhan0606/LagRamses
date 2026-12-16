"""Fit spherical halo profiles to synthetic QUMOND only, then freeze the fits."""
from pathlib import Path
import csv
import json
import sys
import numpy as np
from scipy.optimize import least_squares
from ddmock import simulations, classify, KPC, NODES
from ddslope import features, ANCHORS, HEIGHTS
from rar_halo_core import light
from ngc2403_external_halo import dm_v2, halo_structure, forward_stellar_mass

LIMITS = (0,1,4)


def fit(b,q,mstar,group,rc,limit):
    r = NODES*KPC
    masses = [a['dmo_m200c_msun'] for a in group]
    lo,hi = [np.log10(min(masses)),-.11],[np.log10(max(masses)),.11]
    if limit:
        lo.append(0.)
        hi.append(1.)
    if limit>1:
        lo.append(1.)
        hi.append(limit)

    def model(x):
        mass = 10**x[0]
        rv,c = halo_structure(mass,x[1])
        n = x[2] if limit else 0.
        scale = x[3] if limit>1 else 1.
        core = rc*scale
        f = (np.tanh(r/core)/np.tanh(rv/core))**n
        dark = dm_v2(r,mass,rv,c)*f
        assert np.all(np.diff(r*dark)>0)
        return b+dark

    def residual(x):
        return np.log10(model(x)[2:9]/q[2:9])

    rng = np.random.default_rng(1762706)
    starts = [np.mean([lo,hi],axis=0),*rng.uniform(lo,hi,(7,len(lo)))]
    trials = [least_squares(residual,x,bounds=(lo,hi),gtol=1e-12,ftol=1e-12,
                            xtol=1e-12,max_nfev=1000) for x in starts]
    best = min((a for a in trials if a.success),key=lambda a:a.cost)
    x = best.x
    mass = 10**x[0]
    rv,c = halo_structure(mass,x[1])
    offset = np.log10(mstar/forward_stellar_mass(mass))
    assert abs(offset)<.150001
    m = model(x)
    dv = np.sqrt(m)-np.sqrt(q)
    rms = lambda v: np.sqrt(np.mean(v**2))
    return m,[mass,c,offset,x[1],x[2] if limit else 0.,
              rc*(x[3] if limit>1 else 1.) if limit else 0.,rms(residual(x)),
              rms(dv[2:9]),rms(dv[[0,1,9,10,11]]),sum(a.success and
              abs(a.cost-best.cost)<1e-9 for a in trials)]


def extend(cases):
    halo = json.loads(Path('halo.json').read_text())
    rc = 1.75*light()['DDO154']
    fits = []
    for s in json.loads(Path('profile.json').read_text())['settings']:
        k = s['height_kpc'],s['box_kpc'],s['mesh']
        if k[1:]!=(64,1024):
            continue
        q = cases[k]['qumond']
        b = np.square(s['baryon_kms'])
        for label in ANCHORS:
            group = halo['observations']['SPARC']['anchors'][label]
            mstar = halo['stellar_mass_anchors_msun'][label]
            last = np.inf
            for limit in LIMITS:
                m,stats = fit(b,q,mstar,group,rc,limit)
                assert stats[6]<=last+1e-8
                last = stats[6]
                cases[k][label,limit] = m
                fits.append([k[0],label,limit,*stats])
    assert len(fits)==12
    write('fits','height anchor limit mass c offset dc exponent core_kpc rms_dex rms_kms outside_kms near_best',fits)


def write(name,header,rows):
    with open(name+'.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow(header.split())
        out.writerows(rows)


def run(folder):
    rows = []
    for half,block,w,data in simulations(folder,extend):
        proj = features(w)
        proj.update(full=np.eye(7),level_slope=np.vstack([np.ones(7)/7,proj['slope']]))
        for kind in ('slope','level_slope','remaining','full'):
            z = {key:raw[:,0]@proj[kind].T for key,raw in data.items()}
            for train,test in [('low','high'),('high','low')]:
                for h in HEIGHTS:
                    for label in ANCHORS:
                        for lim in (-1,*LIMITS):
                            key = label if lim==-1 else (label,lim)
                            rates = classify(z[h,'qumond',train],z[h,key,train],
                                             z[h,'qumond',test],z[h,key,test])
                            rows.append([half,block,train,test,h,label,kind,lim,*rates])
    assert len(rows)==768
    with open('previous.csv') as f:
        old = [r[:6]+r[10:] for r in list(csv.reader(f))[1:] if r[6:10]==['nominal','slope','0','0']]
    replay = [[str(x) for x in r[:6]+r[8:]] for r in rows if r[6:8]==['slope',-1]]
    assert len(replay)==48 and replay==old
    write('cases','half block train test height anchor feature limit Q_correct Q_wrong H_correct H_wrong pass',rows)
    summary = []
    for kind in ('slope','level_slope','remaining','full'):
        for lim in (-1,*LIMITS):
            a = np.array([r[8:] for r in rows if r[6:8]==[kind,lim]])
            power = np.minimum(a[:,0],a[:,2])
            summary.append([kind,lim,int(a[:,4].sum()),power.min(),np.median(power),power.max(),
                            np.max(a[:,[1,3]])])
    write('summary','feature limit pass min_recovery median_recovery max_recovery max_error',summary)


if __name__=='__main__':
    run(Path(sys.argv[1]))
