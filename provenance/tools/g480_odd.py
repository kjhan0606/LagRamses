"""Orientation RMS of opposite-aperture gravity bends through degree three."""
from scipy.special import eval_legendre
from ngc2403_radial_contrast import contrast_weights
from pathlib import Path
import json
import h5py
import numpy as np
from scipy.spatial import cKDTree
from rar_dwarf_rank import write
from lvhis_na import read


def aperture(l):
    a = np.arange(-5,6)*2*np.pi/64
    return 4*eval_legendre(l,np.cos(a[:,None]-a)).mean()/(2*l+1)

def power(l,u,w):
    first = w@u
    a = first@first
    if l==1:
        return a
    assert l==3
    tensor = np.einsum('n,ni,nj,nk->ijk',w,u,u,u)
    return (5*np.sum(tensor**2)-3*a)/2

def test():
    rng = np.random.default_rng(480)
    u = rng.normal(size=(16,3))
    u /= np.linalg.norm(u,axis=1)[:,None]
    w = rng.normal(size=len(u))
    for l in [1,3]:
        np.testing.assert_allclose(power(l,u,w),w@eval_legendre(l,u@u.T)@w)
        assert 0<aperture(l)<4/(2*l+1)
    np.testing.assert_allclose(aperture(1),4/3*np.mean(np.cos(np.arange(-5,6)*2*np.pi/64))**2)

def odd(dx,mp,r,t):
    s = np.linalg.norm(dx,axis=1)
    assert not np.any(s==r[:,None])
    u = dx/np.where(s>0,s,1)[:,None]
    np.testing.assert_allclose(t@[1.,1.,1.],0,atol=1e-14)
    np.testing.assert_allclose(t@np.log(r),0,atol=1e-14)
    out = {}
    for l in (1,3):
        x = s/r[:,None]
        f = (l+1)*x**l
        f[x>1] = -l*x[x>1]**(-l-1)
        w = t@(f/r[:,None]**2)*mp*4.30091e-6*1e6/3.08567758149e19
        if l==1:
            np.testing.assert_allclose(w[s>max(r)],0,atol=1.e-26)
        out[f'rms{l}'] = np.sqrt(aperture(l)*power(l,u,w))
        out[f'null{l}'] = np.sqrt(aperture(l)*(w@w))
    for k in ('rms','null'):
        out[k] = np.hypot(out[k+'1'],out[k+'3'])
    return out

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
        radii = np.arange(120,201,16)
        triples,weights = contrast_weights(np.log10(radii),2)
        for idx,t in zip(triples,weights):
            for cut in (1,3):
                v = odd(dx[s<=cut*rv],mp[0],radii[idx]*scale,t)
                rows.append(dict(center=name,mid=radii[idx[1]],cut=cut,**v))
    assert len(rows)==20
    write(Path('moments.csv'),rows)
    for row in rows[1::2]:
        print(row['center'],row['mid'],row['rms'],row['null'],row['rms']/row['null'])
    print('maximum absolute RMS change',max(abs(a['rms']-b['rms']) for a,b in zip(rows[::2],rows[1::2])))

if __name__=='__main__':
    test()
    main()
