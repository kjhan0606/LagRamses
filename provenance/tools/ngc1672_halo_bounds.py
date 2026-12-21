"""Bound the minimax speed difference for one NFW halo at fixed ring radii."""
import numpy as np

from ngc2403_external_halo import halo_structure, dm_v2, M_PER_KPC


def refine(b, projection, R, q, lo, hi, *, response=None):
    factor=R*M_PER_KPC/1.e6
    if response is not None:
        assert response.shape == (len(q),len(R)) and np.all(response>=0)
        assert np.all(response.sum(axis=1)>0)
    def observe(circular):
        projected = circular*projection
        return projected if response is None else projected @ response.T

    N=512 if response is None else 128
    dm=np.log(hi/lo)/N
    m=np.geomspace(lo,hi,N+1)[:,None,None]
    dc=np.linspace(-.11,.11,N+1)[None,:,None]
    rh,c=halo_structure(m,dc)
    assert rh.min()>R.max()
    dark=dm_v2(R,m,rh,c)
    assert dark.shape==(N+1,N+1,len(R)) and dark.min()>0
    # Monotonic speed at each radius encloses all halo values in each cell.
    def evaluate(x,y):
        mass=lo*np.exp(x*dm)
        radius,con=halo_structure(mass,-.11+.22*y/N)
        vel=observe(np.sqrt(b*factor+dm_v2(R,mass[:,None],radius[:,None],con[:,None])))
        return vel,mass,con
    def lower_distance(low,high):
        return np.maximum(0,np.maximum(low-q,q-high)).max(axis=-1)
    grid=observe(np.sqrt(b*factor+dark))
    assert (np.diff(grid,axis=0)>0).all() and (np.diff(grid,axis=1)>0).all()
    bound=lower_distance(grid[:-1,:-1],grid[1:,1:])
    errors=np.max(abs(grid-q),axis=2)
    i,j=np.unravel_index(errors.argmin(),errors.shape)
    upper=float(errors[i,j]);solution=(grid[i,j],float(m[i,0,0]),float(c[i,j,0]))
    x,y=np.nonzero(bound<=upper+1e-9)
    width=1.
    for _ in range(20):
        assert 0<len(x)<1000000
        v,ms,cs=evaluate(x+width/2,y+width/2)
        error=np.max(abs(v-q),axis=1);k=error.argmin()
        if error[k]<upper:
            upper=float(error[k]);solution=(v[k],float(ms[k]),float(cs[k]))
        low=evaluate(x,y)[0]; high=evaluate(x+width,y+width)[0]
        d=lower_distance(low,high)
        lower=max(0.,float(d.min())-1e-9)
        assert lower<=upper
        if upper-lower<.001:
            return lower,upper,solution
        width/=2;keep=d<=upper+1e-9
        x=np.concatenate([x[keep]+width*i for i in (0,0,1,1)])
        y=np.concatenate([y[keep]+width*j for j in (0,1,0,1)])
    raise RuntimeError('Speed interval unresolved')

