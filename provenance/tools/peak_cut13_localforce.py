"""Difference of two spherical means of acceleration at fixed centres."""
import json
import numpy as np
from scipy.spatial import cKDTree
from scipy.integrate import quad
from peak_particle_phase import read, centres, deposit
from peak_cut13_compare import read as acceleration

# Shell theorem for a normalized spherical window proportional to (1-t^2)^3.
# Return its enclosed fraction divided by distance cubed, including d=0.
def kernel(d, radius):
    u = (d/radius)**2
    return np.where(u <= 1, (315/16)/radius**3 * (1/3-u*(3/5-u*(3/7-u/9))),
                    np.maximum(d,radius)**-3.)

def force(dx, m, radius):
    d = np.linalg.norm(dx,axis=1)
    return ((kernel(d,radius)-kernel(d,16))*m) @ dx / (4*np.pi)

for r in (4,8,16):
    for d in (.1,1.,3.7,4.,8.,15.5,16.,22.):
        exact = quad(lambda t:t*t*(1-t*t)**3,0,min(1,d/r))[0]*315/16
        np.testing.assert_allclose(kernel(d,r)*d**3,exact,rtol=1e-12,atol=0)
    np.testing.assert_array_equal(force(np.array([[0.,0,0],[18.,1,0]]),np.ones(2),r),0)
    np.testing.assert_allclose(force(np.array([[1.,0,0],[-1.,0,0]]),np.ones(2),r),0,atol=1e-16)

v = {}
for level,h in [(13,2),(14,1)]:
    x,m,scale = read(f'l{level}',level)
    tree = cKDTree(x)
    neighbours = tree.query_ball_point(centres,16)
    grid = deposit(x,m,h,np.full(3,.5))
    width = 16//h
    idx = np.indices((2*width,)*3).reshape(3,-1).T-width
    dx = (idx+.5)*h
    assert abs(centres).max()+16+h <= 68
    for r in (4,8):
        v[level,r,'direct'] = scale*np.array([force(x[ii]-p,m[ii],r) for p,ii in zip(centres,neighbours,strict=True)])
        v[level,r,'cic'] = scale*np.array([force(dx,grid[tuple((idx+p//h+len(grid)//2).T)],r) for p in centres])
    del tree, neighbours, x,m,grid
    # read() volume-averages the L14 octets before either field is filtered.
    g = acceleration('l',level)
    assert g.shape == (3,96,96,96)
    j = np.indices((16,)*3).reshape(3,-1).T-8
    d2 = np.sum(((j+.5)*2)**2,axis=1)
    def weights(r):
        w = np.maximum(0,1-d2/r**2)**3
        return w/w.sum()
    for r in (4,8):
        w = weights(r)-weights(16)
        np.testing.assert_allclose(w.sum(),0,atol=1e-14)
        np.testing.assert_allclose(w@j,0,atol=1e-13)
        v[level,r,'amr'] = np.array([g[(slice(None),)+tuple((j+p//2+48).T)]@w for p in centres])
    del g

def compare(a,b):
    norm = np.linalg.norm
    return dict(rms=norm(b)/np.sqrt(len(b)),relative=norm(a-b)/norm(b),
                cosine=np.vdot(a,b)/norm(a)/norm(b))
out={}
with open('forces.csv','x') as f:
    print('level,radius,method,i,j,k,gx,gy,gz',file=f)
    for (level,r,key),a in v.items():
        assert np.isfinite(a).all()
        for p,y in zip(centres,a,strict=True):
            print(level,r,key,*p,*y,sep=',',file=f)
for r in (4,8):
    row={k:compare(v[13,r,k],v[14,r,k]) for k in ('direct','cic','amr')}
    for k in ('direct','cic'):
        row[k+'_vs_amr_change']=compare(v[13,r,k]-v[14,r,k],v[13,r,'amr']-v[14,r,'amr'])
    out[r]=row
print(json.dumps(out,indent=2,allow_nan=False))
