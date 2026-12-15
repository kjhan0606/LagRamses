"""Resolution audit of the parent dwarf traces, without a halo shape selection."""
from pathlib import Path
import csv
import json
import sys
import h5py
import numpy as np
from scipy.spatial import cKDTree
from ddo133_particleforce import check,field,kernel,G


# Angular radii (arcsec) and distances (kpc) from ddo47_outer,
# ddo52_contrast_bound, ddo133_quadscore and ddo154_angular.
APERTURES = {
    'DDO47': (np.arange(120.,211.,15.),5200),
    'DDO52': (np.array([36.,72.,108.]),10300),
    'DDO133': (np.arange(110.,166.,11.),3500),
    'DDO154': (np.arange(120.,301.,30.),4040),
}


def read(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def save(file,rows):
    with file.open('x') as f:
        w = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def local(xyz,centre,box):
    d = xyz-centre
    return (d-np.rint(d))*box


def verify_force(xyz,mass,rings):
    # Fixed box axes for a numerical identity only. No physical disc is defined.
    actual = field(xyz,mass,rings)
    r = np.linalg.norm(xyz,axis=1)
    valid = r>0
    weight = 3.75*((xyz[valid,0]-1j*xyz[valid,1])/r[valid])**2
    direct = G*mass*(kernel(r[valid],rings)@weight)
    np.testing.assert_allclose(actual.ravel(),direct,rtol=1.e-9,atol=1.e-8)
    return np.max(abs(actual.ravel()-direct))


def main(snap,cat,trace,out):
    check()
    np.testing.assert_allclose(local(np.array([[.99,.01,.5]]),[.01,.99,.5],100),[[-2,2,0]])
    meta = json.loads((cat/'summary.json').read_text())
    assert Path(meta['snapshot'])==snap
    box = 1000*meta['box_mpc_h']/meta['h']
    mass = meta['particle_mass_msun']
    centres = json.loads((trace/'centers.json').read_text())
    groups = {int(row['group_id']):row for row in read(trace/'groups.csv')}
    assert len(centres)==len(groups) and set(groups)=={a['group_id'] for a in centres}
    with h5py.File(snap,'r') as f:
        head = f['header'].attrs
        p = f['particles']
        n = len(p['identity'])
        assert n==meta['particle_count'] and n in (256**3,512**3)
        assert abs(np.asarray(head['aexp']).item()-1)<1e-8
        np.testing.assert_allclose(box,1e5*np.asarray(head['boxlen_ini']).item()/np.asarray(head['h0']).item())
        xyz = np.empty((n,3))
        for k in range(3):
            xyz[:,k] = p[f'x_{k+1}'][:]
        ids = p['identity'][:]
        for start in range(0,n,1048576):
            sl = slice(start,start+1048576)
            assert np.all(p['ptypep'][sl]==0) and np.all(p['mass'][sl]==1/n)
    tree = cKDTree(xyz,boxsize=1.)
    rows = []
    intervals = []
    residual = 0.
    with np.load(trace/'traces.npz') as saved:
        for obj in centres:
            g = obj['group_id']
            group = groups[g]
            assert len(obj['centers'])==5
            origin = obj['centers'][0]
            assert origin['method']=='hop'
            R = origin['r200c_mpc']*1000
            hop = np.array(origin['center_box'])
            ix = np.asarray(tree.query_ball_point(hop,2*R/box+1e-12))
            offsets = local(xyz[ix],hop,box)
            d = np.linalg.norm(offsets,axis=1)
            trace_ids = saved[f'g{g}_r2_ids']
            assert len(trace_ids)==int(group['count_r2'])
            assert np.isin(ids[ix[d<=2*R]],trace_ids).all()
            for centre in obj['centers']:
                pos = np.array(centre['center_box'])
                # Use the same physical aperture around every centre, including failed alternatives.
                idx = tree.query_ball_point(pos,2*R/box)
                points = local(xyz[idx],pos,box)
                radius = np.linalg.norm(points,axis=1)
                assert radius.max()<=2*R+1e-6
                ranked = sorted(set(a.split('_')[0] for a in obj['ranks']))
                for galaxy in ranked:
                    angles,distance = APERTURES[galaxy]
                    rings = angles*distance*np.deg2rad(1/3600)
                    delta = verify_force(points,mass,rings)
                    residual = max(residual,delta)
                    shell = np.diff([(radius<=r).sum() for r in rings])
                    for j,count in enumerate(shell):
                        intervals.append(dict(galaxy=galaxy,group_id=g,centre=centre['method'],
                                              lo_arcsec=angles[j],hi_arcsec=angles[j+1],
                                              lo_kpc=rings[j],hi_kpc=rings[j+1],particles=count))
                    rows.append(dict(galaxy=galaxy,group_id=g,passes=group['passes'],centre=centre['method'],
                                     offset_kpc=np.linalg.norm(local(pos,hop,box)),r200_kpc=R,
                                     n200=int(sum(radius<=R)),central=int(sum(radius<1.e-8)),
                                     inner=int(sum(radius<=rings[0])),outer=int(sum(radius<=rings[-1])),
                                     shell_min=int(min(shell)),shell_max=int(max(shell)),shell_total=int(sum(shell)),
                                     empty=int(sum(shell==0)),n_intervals=len(shell)))
    out.mkdir()
    print('particles',n,'mass',mass,'groups',len(groups),'max_abs_field_check',residual)
    if rows:
        save(out/'centres.csv',rows)
        save(out/'intervals.csv',intervals)
    for galaxy in APERTURES:
        selected = [row for row in rows if row['galaxy']==galaxy]
        if not selected:
            print(galaxy,'no ranked groups')
            continue
        for key in ('hop','peak','centroid64','centroid128','centroid256'):
            sub = [row for row in selected if row['centre']==key]
            assert len(sub)*5==len(selected)
            print(galaxy,key,len(sub),'empty_any',sum(row['empty']>0 for row in sub),
                  'empty_all',sum(row['empty']==row['n_intervals'] for row in sub),
                  'peak_at_origin',sum(row['central']>0 for row in sub),
                  'outer_max',max(row['outer'] for row in sub),'interval_total_max',max(row['shell_total'] for row in sub))
        for g in sorted({row['group_id'] for row in selected if row['passes']=='True'}):
            sub = [row for row in selected if row['group_id']==g]
            print('screened',galaxy,g,'outer',[row['outer'] for row in sub],'intervals',[row['shell_total'] for row in sub])
    (out/'check.txt').write_text(f'groups={len(groups)} rows={len(rows)} max_abs={residual}\n')


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
