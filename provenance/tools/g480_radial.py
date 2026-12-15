"""Radial gravitational monopole and quadrupole of a truncated particle sample."""
from pathlib import Path
import json
import h5py
import numpy as np
from scipy.spatial import cKDTree
from rar_dwarf_rank import write
from lvhis_na import read

def measure(dx,m,r,fine):
    s = np.linalg.norm(dx,axis=1)
    assert r>0 and np.all(m>0) and np.all(s!=r)
    inside = s<r
    mass = m[inside].sum()
    assert mass>0
    u = dx/np.where(s>0,s,1)[:,None]
    w = 3*m*(s/r)**2
    w[~inside] = -2*m[~inside]*(r/s[~inside])**3
    q = (3*(u.T*w)@u-np.eye(3)*w.sum())/(2*mass)
    np.testing.assert_allclose(q.trace(),0,atol=1e-11)
    return dict(n=int(inside.sum()),mass=mass,coarse_mass_fraction=m[inside & ~fine].sum()/mass,
                q_rms=np.sqrt(2/15)*np.linalg.norm(q),null_rms=np.linalg.norm(w)/np.sqrt(5)/mass,
                **{f'q{i}{j}':q[i,j] for i,j in zip(*np.triu_indices(3))})

def test():
    x = np.array([[0.,0,0],[.5,0,0],[0,0,2.]])
    v = measure(x,np.array([1.,2,3]),1.,np.array([True,False,True]))
    np.testing.assert_allclose([v['q00'],v['q22'],v['coarse_mass_fraction'],v['null_rms']],
                               [.625,-.5,2/3,np.hypot(1.5,.75)/np.sqrt(45)])
    iso = measure(np.eye(3),np.ones(3),2.,np.ones(3,bool))
    assert iso['q_rms']<1.e-12 and iso['null_rms']>0

def main():
    root = Path('provenance/results/ngc1744_parent_1758264/products')
    meta = json.loads((root/'center_sensitivity.json').read_text())
    centers, = [g['centers'] for g in meta['candidates'] if g['group_id']==480]
    counts = {v['center']:v for v in read(root/'counts.csv') if v['group']=='480'}
    mp = np.array([float(v['m200'])/float(v['n256']) for v in read(root/'mass.csv')])
    np.testing.assert_allclose(mp,mp[0],rtol=1e-10)
    with h5py.File(meta['snapshot']) as f:
        h = f['header'].attrs
        length = np.asarray(h['boxlen_ini']).item()*1e5/np.asarray(h['h0']).item()
        assert abs(length-25000/.6736)<.01 and abs(np.asarray(h['aexp']).item()-1)<1e-8
        p = f['particles']
        assert np.all(p['mass'][:]==1./256**3)
        xyz = np.column_stack([p[f'x_{j}'][:] for j in (1,2,3)]).astype(float)
    tree = cKDTree(xyz,boxsize=1.)
    scale = 9300*np.deg2rad(1/3600)
    rows = []
    for c in centers:
        name = c['center_method']
        ref = counts[name]
        x = np.array(c['center_box'])
        rv = 1000*c['r200c_mpc']
        dx = xyz[tree.query_ball_point(x,3*rv/length)]-x
        dx = (dx-np.rint(dx))*length
        s = np.linalg.norm(dx,axis=1)
        bins = np.histogram(s,np.arange(112,209,16)*scale)[0]
        np.testing.assert_array_equal(bins,[int(ref[f'n{j}']) for j in range(120,201,16)])
        assert (s<112*scale).sum()==int(ref['n_inner'])
        assert abs((s<rv).sum()-c['n200c_equiv'])<1
        for j in range(120,201,16):
            r = j*scale
            for cut in (1,3):
                crop = dx[s<=cut*rv]
                v = measure(crop,np.full(len(crop),mp[0]),r,np.ones(len(crop),bool))
                rows.append(dict(center=name,arcsec=j,kpc=r,cut_r200=cut,
                                 g0_si=4.30091e-6*v['mass']/r**2*1e6/3.08567758149e19,**v))
    assert len(rows)==60
    write(Path('moments.csv'),rows)
    for j in range(120,201,16):
        samples = [v for v in rows if v['arcsec']==j and v['cut_r200']==3]
        print(j,*(f'{k}={min(v[k] for v in samples):.5g}..{max(v[k] for v in samples):.5g}'
                  for k in ('n','g0_si','q_rms','null_rms')))
    print('largest change in q_rms',max(abs(a['q_rms']-b['q_rms']) for a,b in zip(rows[::2],rows[1::2])))
    print('q_rms above null RMS',sum(v['q_rms']>v['null_rms'] for v in rows[1::2]),'of 30')

if __name__=='__main__':
    test()
    main()
