"""Equal mass moments in initial lattice coordinates for the Group 480 zoom."""
from pathlib import Path
import sys
import numpy as np
from g480_scale import read, restrict, write


def lattice(xyz):
    # Unwrap compact patches across periodic faces before taking the centroid.
    cells = (xyz.astype(float)-xyz[0]+128)%256-128
    assert np.all(np.ptp(cells,axis=0)<128)
    sub = (np.indices((4,4,4))[::-1].reshape(3,-1).T-1.5)/4
    return (cells[:,None,:]+sub)/256


def moment(x,f):
    a,b = (v.reshape(-1,3) for v in (x,f))
    return np.cross(a-a.mean(0),b-b.mean(0)).mean(0)


def angle(x,y):
    assert np.linalg.norm(x)*np.linalg.norm(y)>0
    return np.degrees(np.arctan2(np.linalg.norm(np.cross(x,y)),x@y))


def bound(variance,level):
    # Cauchy bound on the mean within-block cross product in box units.
    w = 2**(level-10)
    rms = np.sqrt(3*(w*w-1)/12)/2**level
    return rms*np.sqrt(variance)


def test():
    xy = np.array([[255,0,5],[0,0,5]])
    x = lattice(xy)
    np.testing.assert_allclose(x,lattice((xy+4)%256))
    z = np.array([0.,0.,1.])
    f = np.cross(z,x)
    np.testing.assert_allclose(moment(x,f),z*np.mean(np.sum((x-x.mean((0,1)))[:,:,:2]**2,axis=-1)),atol=1e-17)
    np.testing.assert_allclose(moment(x,f),moment(x+3,f+5),atol=1e-16)
    np.testing.assert_allclose(moment(x,2*x),0,atol=1e-17)
    assert angle(z,[1,0,0])==90
    for l in (11,12):
        w = 2**(l-10)
        dx = (np.indices((w,w,w)).reshape(3,-1).T-(w-1)/2)/2**l
        vals = np.cross(z,dx)
        assert np.linalg.norm(moment(dx,vals))<=bound(np.mean(np.sum(vals**2,axis=-1)),l)
        full = moment(x[:,:,None,:]+dx,f[:,:,None,:]+vals)
        np.testing.assert_allclose(full,moment(x,f)+moment(dx,vals),atol=1e-17)


def run(members,*paths):
    with np.load(members) as data:
        x = lattice(data['xyz'])
        v,i = data['virial_votes'],data['inner_votes']
    rows,changes = [],[]
    regions = dict(virial_all=v==5,virial_any=v>0,inner_any=i>0,full=v>=0)
    prev = {}
    for level,path in enumerate(paths,11):
        raw = read(path,level)
        g,u = raw[:,:,3:6],raw[:,:,7:]
        variance = raw[:,:,6]-np.sum(g*g,axis=-1)
        assert variance.min()>=-1.e-12*raw[:,:,6].max()
        for name,take in regions.items():
            delta = bound(variance[take].mean(),level)
            t = moment(x[take],g[take])
            j = moment(x[take],u[take])
            norm = np.linalg.norm(t)
            assert delta<norm
            for k in (8,9,10):
                r,a,b = (restrict(z[take],k) for z in (x,g,u))
                tk,jk = moment(r,a),moment(r,b)
                rows.append(dict(level=level,region=name,parents=take.sum(),block=k,
                                 fallback=raw[take,:,1].mean(),coarser=raw[take,:,2].mean(),
                                 tx=tk[0],ty=tk[1],tz=tk[2],jx=jk[0],jy=jk[1],jz=jk[2],
                                 angle_deg=angle(tk,jk),torque_to_l10_deg=angle(tk,t),
                                 frac_to_l10=np.linalg.norm(tk-t)/norm,
                                 l10_bound=delta,l10_bound_fraction=delta/norm,
                                 l10_bound_deg=np.degrees(np.arcsin(delta/norm))))
            # Independently reconstruct the part removed by averaging to L8.
            local = np.cross(x[take]-x[take].mean(1,keepdims=True),
                             g[take]-g[take].mean(1,keepdims=True)).mean((0,1))
            coarse = moment(x[take].mean(1),g[take].mean(1))
            np.testing.assert_allclose(t,coarse+local,rtol=1e-10,atol=1e-21)
            if level==11:
                prev[name] = t,j,delta
            else:
                a,b,e = prev[name]
                changes.append(dict(region=name,torque_deg=angle(a,t),spin_proxy_deg=angle(b,j),
                                    rel_torque=np.linalg.norm(t-a)/np.linalg.norm(a),
                                    rel_spin_proxy=np.linalg.norm(j-b)/np.linalg.norm(b),
                                    lower_abs=max(0.,np.linalg.norm(t-a)-delta-e),
                                    upper_abs=np.linalg.norm(t-a)+delta+e))
    write(Path('moments.csv'),rows)
    if changes:
        write(Path('changes.csv'),changes)


if __name__=='__main__':
    test()
    if sys.argv[1:]!=['--test']:
        run(*map(Path,sys.argv[1:]))
