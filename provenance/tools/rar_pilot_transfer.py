"""Fit one concentration outside the union of archived pilot bend radii."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize_scalar
from ngc2403_external_halo import dm_v2, write_table
from ngc2403_cpu512_radial_holdout import M_PER_KPC

src, out = map(Path,sys.argv[1:])
out.mkdir()
def read(file):
    return json.loads((src/file).read_text())
def rows(file):
    with (src/file).open() as stream:
        return list(csv.DictReader(stream))

summary = {d['label']: d for d in read('summary.json')}
terms = {(d['case'],d['anchor'],float(d['stellar_offset']),float(d['c_offset'])):
         float(d['new_gap']) for d in rows('terms.csv')}
results, masks = [], []


def experiment(gal, anchor, offset, halo, r, models, contrasts):
    mass,rv,c = halo
    assert np.all(np.diff(r)>0) and r[-1]<rv
    indices = []
    for rr,w in contrasts:
        j = np.searchsorted(r,rr)
        np.testing.assert_array_equal(r[j],rr)
        assert len(set(j))==6 and abs(sum(w))<1e-12
        indices.append(j)
    test = np.unique(indices)
    assert len(test)==(7 if gal=='DDO154' else 6)
    b,q = np.array([(b,q) for _,b,q in models]).transpose(1,0,2)
    assert np.min([b,q])>0
    for guard in (0,1):
        train = np.min(abs(np.arange(len(r))[:,None]-test),axis=1)>guard
        assert train.sum()>=3 and not train[test].any()
        if offset==0 and anchor!='zhang_photometry':
            for i,rad in enumerate(r):
                masks.append(dict(galaxy=gal,guard=guard,r_kpc=rad,
                                  role='train' if train[i] else ('test' if i in test else 'buffer')))
        def loss(dc):
            # No access to test or buffer velocities in the objective.
            n = np.sqrt(b[:,train]+dm_v2(r[train],mass,rv,c*10**dc))
            return np.sqrt(np.mean((n-q[:,train])**2,axis=1)).max()
        fit = minimize_scalar(loss,method='bounded',bounds=(-.10,.10),options={'xatol':1e-10})
        assert fit.success
        dc = min((-.10,0.,fit.x,.10),key=loss)
        assert loss(dc)<=min(map(loss,np.linspace(-.1,.1,201)))+1.e-7
        for k,(tag,_,_) in enumerate(models):
            def gap(shift):
                return np.log10(q[k]**2/(b[k]+dm_v2(r,mass,rv,c*10**shift)))
            for i,((rr,w),j) in enumerate(zip(contrasts,indices),1):
                prefix = gal+'_'+('pair'+str(i)+'_' if gal=='DDO154' else '')
                case = prefix+tag+'_125to62.5'
                np.testing.assert_array_equal(rr,summary[case]['radii_kpc'])
                for old in (-.11,0.,.11):
                    np.testing.assert_allclose(w@gap(old)[j],terms[case,anchor,offset,old],
                                               rtol=0,atol=3e-13)
                sig = summary[case]['sigma_diagonal_dex']
                before,after = (float(w@gap(t)[j]) for t in (0.,dc))
                results.append(dict(galaxy=gal,anchor=anchor,offset=offset,guard=guard,
                                    source=tag,pair=i,train=int(train.sum()),m200=mass,
                                    c0=c,dc=dc,c=c*10**dc,base_rms=loss(0.),fit_rms=loss(dc),
                                    base_dex=before,fit_dex=after,sigma_dex=sig,
                                    base_units=before/sig,fit_units=after/sig))


models = []
for ml in (.5,.7):
    a = read(f'mesh_{ml}.json')
    g, = [d for d in a['grids'] if d['cell_kpc']==.0625]
    p = a['bends']
    rr = p['inner_kpc']+p['outer_kpc']
    r = np.array(g['spherical_radii_kpc'])
    if models:
        np.testing.assert_array_equal(r,previous)
        np.testing.assert_array_equal(rr,contrast[0])
        np.testing.assert_allclose(p['weights'],contrast[1],rtol=0,atol=1e-13)
    previous = r
    contrast = rr,np.array(p['weights'])
    b,q2 = [np.array(g[k+'_midplane_m_s2'])*r*M_PER_KPC/1e6 for k in ('newtonian','qumond')]
    models.append((f'ml{ml}',b,np.sqrt(q2)))
for h in rows('halo.csv'):
    if float(h['distance_mpc'])==3.16 and float(h['c_offset_dex'])==0:
        halo = tuple(float(h[k]) for k in ('dmo_m200c_msun','r200c_kpc','concentration'))
        experiment('NGC2403','FR02',float(h['stellar_offset_dex']),halo,r,models,[contrast])

d = read('bends.json')
pairs, = [a['common_pairs'] for a in d['common'] if a['tolerance_dex']==.05]
scan, = [s for s in d['settings'][0]['bends']['scan'] if s['tolerance_dex']==.05]
contrasts = []
for p in pairs:
    item, = [x for x in scan['pairs'] if all(x[k]==p[k] for k in ('stride','inner_kpc','outer_kpc'))]
    contrasts.append((p['inner_kpc']+p['outer_kpc'],np.array(item['observation']['weights'])))
r = np.array(d['radii_kpc'])
models = []
for g in read('ring_fields.json'):
    if g['box_kpc']==64 and g['mesh']==1024:
        np.testing.assert_array_equal(r,g['radii_kpc'])
        models.append(('h'+str(g['height_kpc']),np.array(g['baryon_kms'])**2,np.array(g['qumond_kms'])))
assert len(models)==2
for anchor,entries in read('halo.json')['observations']['SPARC']['anchors'].items():
    for h in entries:
        if h['concentration_offset_dex']==0:
            halo = tuple(h[k] for k in ('dmo_m200c_msun','r200c_kpc','c200c'))
            experiment('DDO154',anchor,h['stellar_offset_dex'],halo,r,models,contrasts)
assert len(results)==60
write_table(out/'cases.csv',results)
write_table(out/'rings.csv',masks)
write_table(out/'nominal.csv',[d for d in results if d['offset']==0 and d['anchor']!='zhang_photometry'])
