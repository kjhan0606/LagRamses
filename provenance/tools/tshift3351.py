"""Null test of the odd density estimator using a translated spherical NFW halo."""
from scipy.special import eval_legendre, roots_legendre
from scipy.optimize import brentq
from tcap3351 import (np, root, orders, read_csv, write_csv, Path, response, T, unpack, rms,
                      halo_structure, quad, phi, dm_v2, M_PER_KPC)

rings = read_csv(root/'tfield3351_1764227'/'rings.csv')
noise = read_csv(root/'tshot3351_1764374'/'noise.csv')
budget = read_csv(root/'tparent3351_1764368'/'budget.csv')
rows,limits = [],[]
u2 = np.array([quad(lambda z:(1-z*z)**l,0,1)[0] for l in orders])


def project(d,n):
    # Offset is along x. The azimuthal average about x of (x-i y)^m on
    # the unit sphere is P_m(x). Integrate over radius and polar cosine.
    t,w = roots_legendre(n)
    angular = eval_legendre(orders[:,None],t)*w/2
    out = []
    for j,(lo,hi) in enumerate(ranges):
        s = ((hi+lo)+(hi-lo)*t[:,None])/2
        dist = np.sqrt(s*s+d*d-2*d*s*t)
        weight = w[:,None]*s*s/(dist*(rs+dist)**2)
        env = np.cos(t[:,None]*np.pi/2)**2
        norm = (weight@(w/2)).sum()
        coeff = 2*(angular@(weight*env).sum(axis=0))/norm/(u2*w2[j])
        out.append(coeff)
    return np.stack(out,axis=1)


def direct(d):
    x = r[:,None]-d*np.cos(phi)
    dist = np.hypot(x,d*np.sin(phi))
    g = dm_v2(dist,m,r200,c)*x/dist**2*1e16/M_PER_KPC
    return T@((g-np.roll(g,180,axis=1))/2)


def mismatch(d):
    a = project(d,48)
    model = unpack(((A@a[:,:,None])[:,:,0]).T)
    exact = direct(d)
    return a,rms(exact),rms(model),rms(model-exact)


for ml in (.5,.7):
    rr = [v for v in rings if float(v['ml'])==ml and v['kind']=='none']
    r = np.array([float(v['kpc']) for v in rr])
    m,c = float(rr[0]['m200']),float(rr[0]['c'])
    r200,cc = halo_structure(m,0.)
    np.testing.assert_allclose(c,cc)
    rs = r200/c
    ranges = [(r[0],r[1]),(r[1],r[2]),(.4*r[0],r[0])]
    w2 = [float(next(v['w2'] for v in budget if float(v['ml'])==ml and int(v['shell'])==j)) for j in range(3)]
    A = T@np.stack([response(r,m,c,*s) for s in ranges],axis=-1).transpose(1,0,2)
    np.testing.assert_allclose(project(0,48),0.,atol=1e-12)
    for d in (0.,.01,.025,.05,.10,.20,.30,.40,.50):
        a,actual,projected,bias = mismatch(d)
        np.testing.assert_allclose(a,project(d,96),atol=2e-10)
        np.testing.assert_allclose(direct(d),-direct(-d),atol=1e-12)
        rows.append(dict(ml=ml,kpc=d,arcsec=d*40/r[0],dipole0=a[0,0],dipole1=a[0,1],dipole2=a[0,2],
                         max_sum=abs(a).sum(axis=0).max(),direct=actual,reconstructed=projected,bias=bias))
    grid = np.linspace(0,.5,51)
    vals = np.array([mismatch(d)[3] for d in grid])
    for ref in noise:
        if float(ref['ml'])!=ml:
            continue
        level = int(ref['level'])
        threshold = float(ref['noise'])
        hits = np.where(vals>=threshold)[0]
        offset = ''
        if len(hits):
            k = hits[0]
            offset = brentq(lambda x:mismatch(x)[3]-threshold,grid[k-1],grid[k])
            np.testing.assert_allclose(mismatch(offset)[3],threshold,rtol=1e-7)
        limits.append(dict(ml=ml,kind=ref['kind'],level=level,noise=threshold,kpc=offset,
                           arcsec=offset*40/r[0] if offset else ''))
assert len(rows)==18 and len(limits)==16
write_csv(Path('offsets.csv'),rows)
write_csv(Path('crossings.csv'),limits)
