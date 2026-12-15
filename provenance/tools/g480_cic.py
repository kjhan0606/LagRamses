"""Static CIC refinement experiment for the six NGC 1744 ring radii."""
from itertools import product
from pathlib import Path
import numpy as np
from scipy.ndimage import convolve, generate_binary_structure
from scipy.spatial.transform import Rotation
from lvhis_na import read
from rar_dwarf_rank import write

BITS = np.array(list(product((0,1),repeat=3)))
FACE = generate_binary_structure(3,1).astype(np.int8)
FACE[1,1,1] = 0
RAD = np.arange(120,201,16)
R = RAD*9300*np.deg2rad(1/3600)
ANGLE = (np.arange(-5,6)[:,None]+[0,32]).ravel()*np.pi/32
RAYS = R[:,None,None]*np.stack([np.cos(ANGLE),np.sin(ANGLE),np.zeros_like(ANGLE)],1)
BOX = 25000/.6736

def expand(mask):
    mask = mask.copy()
    for threshold in (1,2,2):
        mask |= convolve(mask.astype(np.int8),FACE,mode='constant')>=threshold
    return mask

def cic(x,n):
    # Absolute coordinate on a grid with lower corner zero.
    x = x-.5
    a = np.floor(x).astype(np.int32)
    assert a.min()>=0 and a.max()<n-1
    x -= a
    idx = (a[:,0]*n+a[:,1])*n+a[:,2]
    out = np.zeros(n**3)
    for i,j,k in BITS:
        w = (x[:,0] if i else 1-x[:,0])*(x[:,1] if j else 1-x[:,1])*(x[:,2] if k else 1-x[:,2])
        out += np.bincount(idx+(i*n+j)*n+k,weights=w,minlength=len(out))
    np.testing.assert_allclose(out.sum(),len(x),rtol=1e-12)
    return out.reshape((n,n,n))

def sample(rng,m,rv,c,mp):
    # Condition a fixed count inside R200 on a smaller spherical support.
    rs = rv/c
    cut = R[-1]+6*BOX/2**15
    f = lambda x: np.log1p(x)-x/(1+x)
    count = rng.binomial(round(m/mp),f(cut/rs)/f(c))
    u = rng.uniform(0,f(cut/rs),count)
    lo,hi = np.zeros(count),np.full(count,cut/rs)
    for _ in range(36):
        x = (lo+hi)/2
        b = f(x)<u
        lo[b] = x[b]
        hi[~b] = x[~b]
    np.testing.assert_allclose(f(x),u,atol=1e-10,rtol=0)
    z = rng.standard_normal((count,3))
    return z*(rs*x/np.linalg.norm(z,axis=1))[:,None]

def test():
    a = np.zeros((9,9,9),bool)
    a[4,4,4] = True
    expected = np.zeros_like(a)
    expected[3:6,3:6,3:6] = True
    np.testing.assert_array_equal(expand(a),expected)
    d = cic(np.array([[3.,3.,3.],[5.5,5.5,5.5]]),8)
    assert d[5,5,5]==1 and (d[2:4,2:4,2:4]==.125).all()

def main():
    root = Path('provenance/results')
    a, = [v for v in read(root/'ngc1744_centres_1751479/products/budgets.csv') if v['case']=='A']
    m,rv,c = (float(a[k]) for k in ('m200','r200','c200'))
    row = read(root/'ngc1744_parent_1758264/products/mass.csv')[0]
    mp = float(row['m200'])/float(row['n256'])/4096
    rng = np.random.default_rng(4801744)
    rows = []
    for trial in range(12):
        phase = rng.random(3)
        targets = RAYS@Rotation.random(random_state=rng).as_matrix()
        xyz = sample(rng,m,rv,c,mp)
        for level in (15,16,17):
            dx = BOX/2**level
            n = 2*(int(np.ceil(R[-1]/dx))+9)
            center = n//2+(phase*2**(level-15))%1
            pos = xyz[np.max(abs(xyz),axis=1)<=R[-1]+6*dx]/dx+center
            d = cic(pos,n)
            points = targets/dx+center
            cells = np.floor(points).astype(int)
            # Parents needed by all eight CIC sites on the proposed child mesh.
            parents = (np.floor(2*points[...,None,:]-.5).astype(int)+BITS)//2
            assert parents.min()>3 and parents.max()<n-4
            for threshold in (4,8):
                mask = d>=threshold
                buffered = expand(mask)
                full = buffered[tuple(np.moveaxis(parents,-1,0))].all(-1)
                raw = mask[tuple(np.moveaxis(cells,-1,0))]
                cover = buffered[tuple(np.moveaxis(cells,-1,0))]
                assert (full<=cover).all() and (raw<=cover).all()
                for j,r in enumerate(RAD):
                    rows.append(dict(trial=trial,refine=threshold,child=level+1,arcsec=r,
                                     direct=raw[j].sum(),buffered=cover[j].sum(),stencil=full[j].sum()))
    write(Path('coverage.csv'),rows)
    for threshold in (4,8):
        for child in (16,17,18):
            sample_rows = [v for v in rows if v['refine']==threshold and v['child']==child]
            counts = np.array([[v[k] for k in ('direct','buffered','stencil')] for v in sample_rows]).reshape(12,6,3)
            print(threshold,child,'of 1584',counts.sum((0,1)),'stencil by ring',counts[:,:,2].sum(0),
                  'complete trials',(counts[:,:,2].sum(1)==132).sum(),flush=True)

if __name__=='__main__':
    test()
    main()
