"""Compare first AMR accelerations with periodic finite-volume FFT solutions."""
import numpy as np
from scipy.fft import rfftn, irfftn


def uniform(density,p,a0):
    """Zero external field. Input is z,y,x. Return acceleration components x,y,z."""
    n = len(density)
    if (density.shape!=(n,n,n) or n%2 or not np.isfinite(density).all() or density.min()<=0
            or not np.isfinite([p,a0]).all() or p<=0 or a0<0):
        raise ValueError("Invalid periodic source")
    eig = -4*n*n*np.sin(np.pi*np.arange(n)/n)**2
    lap = eig[:,None,None]+eig[None,:,None]+eig[None,None,:n//2+1]
    lap[0,0,0] = 1.
    def solve(rhs):
        f = rfftn(rhs,workers=1)/lap
        f[0,0,0] = 0.
        return irfftn(f,workers=1)
    def grad(phi):
        return [(np.roll(phi,-1,i)-np.roll(phi,1,i))*(n/2) for i in range(3)]
    rhs = p*(density-density.mean())
    phi = solve(rhs)
    slopes = grad(phi)
    extra = np.zeros_like(phi)
    for i in range(3):
        normal = n*(np.roll(phi,-1,i)-phi)
        mag2 = normal**2
        for j in range(3):
            if i!=j:
                mag2 += (.5*(slopes[j]+np.roll(slopes[j],-1,i)))**2
        mag = np.sqrt(mag2)
        ratio = np.divide(a0,mag,out=np.zeros_like(mag),where=mag>0)
        flux = normal*2*ratio/(1+np.sqrt(1+4*ratio))
        extra += n*(flux-np.roll(flux,1,i))
    if abs(extra.sum())>1.e-12*np.abs(extra).sum():
        raise ValueError("Nonconservative face flux")
    return -np.stack(slopes[::-1],axis=-1),-np.stack(grad(solve(rhs+extra))[::-1],axis=-1)


def blocks(cube,m):
    n = len(cube)
    if n%m:
        raise ValueError("Unaligned grids")
    return cube.reshape(m,n//m,m,n//m,m,n//m,*cube.shape[3:]).mean(axis=(1,3,5))


def sample(cube,leaves):
    result = np.empty((len(leaves),3))
    for level in (4,5):
        take = leaves[:,1]==level
        idx = (leaves[take,4:1:-1]*2**level).astype(int)
        result[take] = blocks(cube,2**level)[tuple(idx.T)]
    return result


def regions(leaves):
    # Rasterize widths independently of the solver's face numbering.
    level = leaves[:,1]
    if set(level)!={4,5}:
        raise ValueError("Expected two levels")
    fine = level==5
    raster = np.zeros((32,)*3,bool)
    raster[tuple((leaves[fine,2:5]*32).astype(int).T)] = True
    boundary = np.zeros_like(raster)
    for i in range(3):
        for shift in (-1,1):
            boundary |= raster!=np.roll(raster,shift,i)
    hit = np.zeros(len(level),bool)
    for m in (16,32):
        take = leaves[:,5]==1/m
        hit[take] = blocks(boundary,m)[tuple((leaves[take,2:5]*m).astype(int).T)]>0
    return dict(all=np.ones(len(level),bool),fine_face=fine&hit,coarse_face=~fine&hit,
                fine_interior=fine&~hit,coarse_interior=~fine&~hit)


def measure(value,ref,volume):
    def dot(x,y):
        return float(volume@np.sum(x*y,axis=1)/volume.sum())
    a,b = dot(value,value),dot(ref,ref)
    d = dot(value-ref,value-ref)
    return dict(reference_rms=b**.5,residual_rms=d**.5,relative_rms=(d/b)**.5 if b else None,
                cosine=dot(value,ref)/(a*b)**.5 if a*b else None)


def compare(leaves,other,source,p,a0):
    np.testing.assert_array_equal(leaves[:,:8],other[:,:8])
    if len(source)!=256 or a0<=0:
        raise ValueError("Missing initial density or MOND scale")
    def fields(n,q):
        return dict(newtonian=n,qumond=q,gap=q-n)
    native = fields(leaves[:,10:13],other[:,10:13])
    masks = regions(leaves)
    report = {}
    previous = None
    for m in (32,64,128):
        ref = fields(*(sample(c,leaves) for c in uniform(blocks(source,m),p,a0)))
        rows = {}
        for label,take in masks.items():
            if not take.any():
                raise ValueError("Empty region "+label)
            v = leaves[take,5]**3
            def scores(data):
                return {name:measure(data[name][take],field[take],v) for name,field in ref.items()}
            rows[label] = dict(volume=float(v.sum()),count=int(take.sum()),native_vs_uniform=scores(native),
                               previous_uniform_vs_uniform=None if previous is None else scores(previous))
        report[str(m)] = rows
        previous = ref
    return report
