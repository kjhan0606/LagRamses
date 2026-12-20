"""Joint sign test for overlapping pairs in the outer disc of FIRE m11b."""
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr

sys.path.insert(0, ".")
import transfer as tr
from transfer import obs, write

cells = len(sys.argv)>2 and sys.argv[2]=="cells"
models = ("gas", "total", "Q", "null55", "null40", "null70", "empirical", "simple")
if cells:
    models += ("total_cell", "Q_cell", "vector_cell", "radial_cell")
methods = ("chosen", "original", "combined")
rows = [t for t in obs.read("intrinsic") if t["host"] == "m11b" and float(t["step"]) == .125
        and float(t["last"]) == 14.75 and int(t["stable"])]
pairs = np.array([(float(t["a"]), float(t["b"])) for t in rows])
chosen, = pairs[[bool(int(t["chosen"])) for t in rows]]
assert len(pairs) == len(set(map(tuple, pairs))) == 232
np.testing.assert_array_equal(chosen, [9.625, 11.75])
rings, ij = np.unique(np.vstack((chosen, [7.75, 10.25], pairs)), return_inverse=True)
ij = ij.reshape(-1, 2)
edges = (8*rings).astype(int)
np.testing.assert_array_equal(edges/8, rings)
# Each annulus covers four consecutive 1/8 kpc bins.
membership = np.abs(np.arange(120)[None,:]+.5-edges[:,None]) < 2.
contrast = np.eye(len(rings))[ij[:,1]] - np.eye(len(rings))[ij[:,0]]
assert np.all(contrast.sum(axis=1) == 0)
with np.load("trials_out.npz", allow_pickle=False) as archive:
    geometry = archive["geom"]
bar = np.array([float(t["bar"]) for t in tr.profile])
assert np.all(bar > 0)
a0 = 1.2e-10
local = (bar/(-np.expm1(-np.sqrt(bar/a0))), bar*(.5+np.sqrt(.25+a0/bar)))
extra = [np.sqrt(obs.radii*np.r_[0., g]/tr.SI) for g in local]


def project(angle, beam, blur):
    flux, ims = tr.project(angle, beam, blur)
    a = np.radians(angle)
    X = np.cos(a)*tr.first + np.sin(a)*np.cross(tr.normal, tr.first)
    Y = np.cross(tr.normal, X)
    u = tr.pos@X
    r = np.hypot(u, tr.pos@Y)
    f = tr.s*u/np.maximum(r, 1.e-12)
    i, j = [np.floor(t/obs.dx+obs.n/2).astype(int) for t in (u, tr.pos@(tr.c*Y-tr.s*tr.normal))]
    def moment(v):
        plane = np.bincount(i*obs.n+j, weights=tr.weights*f*np.interp(r, obs.radii, v), minlength=obs.n**2)
        return blur(plane.reshape(obs.n, obs.n))
    np.testing.assert_allclose(moment(tr.curves[1]), ims[2], atol=1.e-7, rtol=1.e-10)
    return flux, np.stack([*ims, *map(moment, extra)])


def measure(light, noise, images, geom, blur, norm, eps, verify):
    r, f = obs.disc(obs.x, obs.y, *geom)
    keep = (r >= .5) & (r < 15.)
    index = np.floor(8*r[keep]).astype(int)
    h = f[keep]
    def bins(x):
        return np.bincount(index, weights=x, minlength=120)
    a = light[keep]
    sums = np.stack([bins(a), bins(a*(h>0)), bins(a*h*h)])
    m, s, d = sums[:, 4:84].reshape(3,20,4).sum(axis=2)
    if m.sum() <= 0 or a.sum() <= 0:
        return None
    use = tr.eligible & (m >= .01*m.sum()) & (s >= .2*m) & (s <= .8*m) & (d > 0)
    if use.sum() < 5:
        return None
    m, s, d = sums@membership.T
    ok = (m >= .01*a.sum()) & (s >= .2*m) & (s <= .8*m) & (d > 0)
    usable = ok[ij].all(axis=1)
    select = usable[2:]
    if not usable.any():
        return None
    src = np.maximum(light, 0.)
    den, num = blur(np.stack([src, src*f*np.sqrt(r/9.)]))[:,keep]
    # Divide each speed by the estimated response to the constant-g law.
    scale = (membership@bins(den*h*h))/(membership@bins(num*h))
    assert np.all(np.isfinite(scale[ok]) & (scale[ok] > 0))
    rows = np.zeros((3, len(rings)))
    rows[:2] = contrast[:2]
    if select.any():
        rows[2] = contrast[2:][select].mean(axis=0)
    good = np.r_[usable[:2], select.any()]
    coeff = rows[good]*np.divide(scale, d, out=np.zeros_like(d), where=ok)
    w = np.zeros((len(coeff), obs.n, obs.n))
    w[:,keep] = (coeff@membership)[:,index]*h
    adj = blur(w)/norm
    sigma = eps*obs.line_scale*np.linalg.norm(adj.reshape(len(coeff),-1), axis=1)
    assert np.all(sigma > 0)
    w = w.reshape(len(coeff), -1)
    expected = w@images.reshape(len(images), -1).T
    if verify and select.any():
        # Independent brute force sum by annulus with the same signed brightness.
        direct = np.zeros(len(images))
        for R, c, x in zip(rings, rows[2], scale):
            if c:
                p = (r >= R-.25) & (r < R+.25)
                direct += c*x*(images[:,p]@f[p])/(light[p]@(f[p]**2))
        np.testing.assert_allclose(expected[-1], direct, atol=1.e-8, rtol=0)
    z = expected + (eps*obs.line_scale*(w@noise.ravel()))[:,None]
    out = np.full((3,len(models),2), np.nan)
    out[good] = np.stack([z,expected], axis=-1)/sigma[:,None,None]
    return out, select.sum()


def sample(key):
    bi, ai = key
    beam, angle = bi+1, 45*ai
    blur, norm, _ = obs.kernel(beam)
    flux, ims = (cell_maps[angle,beam] if cells else project(angle, beam, blur))
    out = np.full((2,128,3,len(models),2), np.nan)
    counts = np.zeros((2,128), int)
    rng = np.random.default_rng(401900+angle+1000*beam)
    for j in range(128):
        z, t = blur(rng.standard_normal((2,obs.n,obs.n)))/norm
        for k, snr in enumerate((30,100)):
            eps = flux.max()/snr
            light = flux+eps*z
            geom = obs.inclination(light, beam/2.354820045) if cells else geometry[bi,ai,k,j]
            if geom is None or not 20 <= geom[0] <= 80:
                continue
            if not np.isfinite(geom).all():
                continue
            result = measure(light, t, ims, geom, blur, norm, eps, j == 0)
            if result is not None:
                out[k,j], counts[k,j] = result
    print(beam, angle, counts.min(), counts.max(), flush=True)
    return out, counts


def quantile(mu, p):
    return brentq(lambda x: ndtr(x-mu).mean()-p, mu.min()-10, mu.max()+10)


if cells:
    from cellfields import make_maps
    cell_maps = make_maps(extra)

with ThreadPoolExecutor(max_workers=4) as pool:
    items = list(pool.map(sample, np.ndindex(2, 8)))
scores = np.array([t[0] for t in items]).reshape(2,8,2,128,3,len(models),2)
counts = np.array([t[1] for t in items]).reshape(2,8,2,128)
np.savez_compressed("joint.npz", scores=scores, counts=counts)

old = {(int(t["beam"]), int(t["snr"]), t["model"]): t for t in obs.read("prior") if t["calibration"] == "held_out"}
angles, summary, support = [], [], []
for bi, k in np.ndindex(2,2):
    beam, snr = bi+1, (30,100)[k]
    data = scores[bi,:,k]
    valid = np.isfinite(data[...,0,0])
    common = valid.all(axis=-1)
    n = counts[bi,:,k][common]
    support.append(dict(beam=beam,snr=snr,common=common.sum(),low=n.min(),median=np.median(n),high=n.max(),
                        **dict(zip(methods,valid.sum(axis=(0,1))))))
    for j, method in enumerate(methods):
        group = data[:,:,j]
        for null in (("null55", "empirical", "simple", "vector_cell", "radial_cell") if cells else ("null55", "empirical", "simple")):
            for subset in ("own","common"):
                use = common if subset == "common" else valid[:,:,j]
                meta = dict(beam=beam,snr=snr,method=method,null=null,subset=subset)
                for ai in range(8):
                    train = use & ((np.arange(8)%4 != ai%4)[:,None])
                    mu = group[train][:,models.index(null),1]
                    lo, hi = [quantile(mu,p) for p in (.025,.975)]
                    kept = group[ai,use[ai]]
                    assert len(kept)
                    for name, values in zip(models, kept.transpose(1,0,2)):
                        z, mu = values.T
                        angles.append(dict(**meta,angle=45*ai,model=name,n=len(z),lo=lo,hi=hi,
                                           rise=ndtr(mu-hi).mean(),fall=ndtr(lo-mu).mean(),
                                           rises=int((z>hi).sum()),falls=int((z<lo).sum())))
                block = angles[-8*len(models):]
                for name in models:
                    rows = [t for t in block if t["model"] == name]
                    n = sum(t["n"] for t in rows)
                    row = dict(**meta,model=name,n=n,
                               **{key:sum(t[key]*t["n"] for t in rows)/n for key in ("rise","fall")},
                               **{key:sum(t[key] for t in rows) for key in ("rises","falls")})
                    if not cells and method=="chosen" and null=="null55" and subset=="own" and name in models[:6]:
                        for key in ("n","rise","fall","rises","falls"):
                            np.testing.assert_allclose(row[key],float(old[beam,snr,name][key]),rtol=0,atol=1.e-9)
                    summary.append(row)
write("support_joint", support)
write("angles", angles)
write("summary", summary)
if cells:
    from cellfields import figure
    figure(summary)
print("JOINT_VERIFIED")
