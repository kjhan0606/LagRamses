"""Project m11b at fixed gas positions and test a constant acceleration with noisy ring velocities."""
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.special import ndtr, ndtri

sys.path.insert(0,".")
import observation as obs
import pairs
from native import assign, field_at, frame, phantom, poisson, unit, write


def circular(phi,at):
    return -R*np.einsum("ij,ij->i",radial,field_at(phi,.125,at))


def signals(angle,beam,blur):
    with np.load("maps.npz",allow_pickle=False) as f:
        flux,moment = f[f"view_{angle}_{beam}"]
    controls = obs.controls(gas,angle,beam,flux,moment,blur)
    a = np.deg2rad(angle)
    X = np.cos(a)*e1+np.sin(a)*np.cross(normal,e1)
    Y = np.cross(normal,X)
    s,c = np.sin(np.pi/3),np.cos(np.pi/3)
    u = p@X
    i,j = [np.floor(t/obs.dx+obs.n/2).astype(int) for t in (u,p@(c*Y-s*normal))]
    def project(values):
        image = np.bincount(obs.n*i+j,weights=w*values,minlength=obs.n**2)
        return blur(image.reshape(obs.n,obs.n))
    factor = s*u/R
    null = project(factor*55.*np.sqrt(R/9.))
    lost = project(~valid)
    extra = [project(factor*np.sqrt(np.where(valid,v,0.))) for v in (L,Q)]
    images = np.stack([*controls,null,*extra])
    # Independently repeat the known-geometry local force fits before adding noise.
    radius,f = obs.disc(obs.x,obs.y,60.,0.)
    # The earlier four-way comparison also required both midplane
    # forces to point inwards. Reproduce that mask only for the audit.
    audit_loss = project(~audit)
    audit_images = [project(factor*np.sqrt(np.where(audit,v,0.))) for v in (L,Q)]
    ref = previous[angle,beam]
    for t in ref:
        mask = abs(radius-float(t["r"]))<.25
        a = f[mask]
        den = (flux[mask]-audit_loss[mask])@(a*a)
        for name,image in zip(("total_cell","Q_cell"),audit_images,strict=True):
            np.testing.assert_allclose(image[mask]@a/den,float(t[name]),rtol=0.,atol=1.e-7)
    assert len(ref)==6
    return flux,images,lost


def fit(bright,ims,lost,geom,blur,norm,noise,error,check):
    radius,f = obs.disc(obs.x,obs.y,*geom)
    pick = (radius>=.5)&(radius<10.5)
    ring = np.floor(2*radius[pick]).astype(int)-1
    h = f[pick]
    def add(values):
        return np.bincount(ring,weights=values,minlength=20)
    flux = bright[pick]
    mass,side = add(flux),add(flux*(h>0))
    denom = add(flux*h*h)
    keep = obs.valid&(mass>=.01*mass.sum())&(side>=.2*mass)&(side<=.8*mass)&(denom>0.)
    assert mass.sum()>0 and keep.sum()>=5
    # Responses for four rings, with no velocity selection.
    ok = keep[indices]
    d = denom[indices]
    miss = add(lost[pick]*h*h)[indices]
    assert (d[ok]>miss[ok]).all()
    d = np.where(ok,d,1.)
    scale = np.ones((6,4))
    scale[4:] = d/(d-miss)
    weights = np.zeros((4,*f.shape))
    weights[:,pick] = (ring[None,:]==indices[:,None])*h/d[:,None]
    flat = weights.reshape(4,-1)
    mu = (ims.reshape(6,-1)@flat.T)*scale
    perturb = error*(flat@noise.ravel())*scale
    velocity = mu+perturb
    # The blur is symmetric. The adjoint maps the ring weights onto white noise.
    adjoint = blur(weights).reshape(4,-1)/norm
    cov = error**2*(adjoint@adjoint.T)
    src = np.maximum(bright,0.)
    projected = blur(src*f*np.sqrt(radius/9.))
    # The numerator weights in flat already include a single factor
    # of f. The normal equation for a velocity fit needs f squared.
    light = blur(src)
    thin = (flat@projected.ravel())/(flat@(light*f).ravel())
    assert np.all(thin[ok]>0)
    if check:
        for a,r in zip(thin,nodes,strict=True):
            sel = np.abs(radius-r)<.25
            exact = (projected[sel]@f[sel])/(light[sel]@(f[sel]**2))
            np.testing.assert_allclose(a,exact,rtol=1.e-11,atol=1.e-12)
    if check:
        np.testing.assert_allclose(cov,cov.T,atol=1.e-12)
        assert np.linalg.eigvalsh(cov).min()>0
    result = np.full((3,3,6,3),np.nan)
    old = np.full((3,3),np.nan)
    loss = 0.
    for k,(i,j) in enumerate(edges):
        if not (ok[i] and ok[j]):
            continue
        loss = max(loss,miss[i]/d[i],miss[j]/d[j])
        vi,vo = velocity[:3,i],velocity[:3,j]
        positive = (vi>0)&(vo>0)
        old[positive,k] = 2*np.log10(vo[positive]/vi[positive])+np.log10(nodes[i]/nodes[j])
        # Near the minor axis a noisy fitted position angle can reverse
        # the projected control. Only its own ratio then loses support.
        def response(v):
            return v[j]/v[i] if min(v[i],v[j])>0. else np.nan
        ratio = np.array([np.sqrt(nodes[j]/nodes[i]),response(thin),response(mu[3])])[:,None]
        a,b = scale[:,j],ratio*scale[:,i]
        sigma = np.sqrt(a*a*cov[j,j]+b*b*cov[i,i]-2*a*b*cov[i,j])
        if check and np.isfinite(ratio[1,0]):
            direct = error*np.linalg.norm(a[:,None]*adjoint[j]-b[1,:,None]*adjoint[i],axis=1)
            np.testing.assert_allclose(direct,sigma[1],rtol=1.e-10)
        result[k,:,:,0] = (velocity[:,j]-ratio*velocity[:,i])/sigma
        result[k,:,:,1] = (mu[:,j]-ratio*mu[:,i])/sigma
        result[k,:,:,2] = sigma
        if np.isfinite(ratio[2,0]):
            assert abs(result[k,2,3,1])<1.e-10
    return result,old,loss

def experiment(view):
    bi,ai = view
    beam,angle = bi+1,45*ai
    blur,norm,_ = obs.kernel(beam)
    flux,images,lost = generated[bi,ai]
    rng = np.random.default_rng(401900+angle+1000*beam)
    scores = np.full((len(obs.snrs),obs.trials,3,3,6,3),np.nan)
    saved = np.full((len(obs.snrs),obs.trials,3,3),np.nan)
    loss = 0.
    for j in range(obs.trials):
        white = rng.standard_normal((2,obs.n,obs.n))
        z,t = blur(white)/norm
        for k,snr in enumerate(obs.snrs):
            ref = pairs.reference[beam,angle,j,snr]
            if ref["status"]!="ok":
                continue
            noise = flux.max()/snr
            bright = flux+noise*z
            geom = obs.inclination(bright,beam/2.354820045)
            np.testing.assert_allclose(geom,[float(ref[key]) for key in ("inc","pa")],atol=1.e-10)
            scores[k,j],saved[k,j],frac = fit(bright,images,lost,geom,blur,norm,t,noise*obs.line_scale,j==0)
            loss = max(loss,frac)
    np.testing.assert_array_equal(np.isfinite(scores[:,:,:,0,0,0]),np.isfinite(scores[:,:,:,1,0,0]))
    np.testing.assert_allclose(saved,archive[bi,ai,:,:,:3,:],rtol=0.,atol=1.e-9)
    print("replayed",beam,angle,"max lost fraction",loss,flush=True)
    return scores


with np.load("m11b_native.npz",allow_pickle=False) as data:
    gas,stars,dm = [data[k] for k in ("gas","star","dm")]
normal = frame(gas,10.)
e1 = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
p,w = gas[:,:3],gas[:,3]*gas[:,7]
plane = p-(p@normal)[:,None]*normal
R = np.linalg.norm(plane,axis=1)
assert R.min()>0
radial = plane/R[:,None]
nodes = np.array([7.75,8.25,9.75,10.25])
indices = np.searchsorted(pairs.ring,nodes)
np.testing.assert_array_equal(pairs.ring[indices],nodes)
with np.load("local.npz",allow_pickle=False) as old:
    archive = old["cube"]
    edges = np.searchsorted(nodes,np.stack([old["a"],old["b"]],axis=1))
    np.testing.assert_array_equal(edges,[[0,2],[0,3],[1,3]])
    np.testing.assert_array_equal(old["snrs"],obs.snrs)
previous = {}
for t in obs.read("local"):
    if t["host"]=="m11b" and t["n"]=="512":
        previous.setdefault((int(t["angle"]),int(t["beam"])),[]).append(t)
bar = poisson(assign([gas,stars],512,.125),.125,.25)
def both(phi):
    return circular(phi,p),circular(phi,plane)
L,Lmid = both(bar+poisson(assign([dm],512,.125),.125,.25))
Q,Qmid = both(bar+poisson(phantom(bar,.125),.125))
del bar
assert np.isfinite([L,Q]).all()
valid = (L>0)&(Q>0)
audit = valid&(Lmid>0)&(Qmid>0)
assert sum(~audit)==138
print("outward",sum(~valid),"lost neutral mass",w[~valid].sum()/w.sum(),flush=True)
generated = {(bi,ai):signals(ai*45,bi+1,obs.kernel(bi+1)[0]) for bi,ai in np.ndindex(2,8)}
print("verified all earlier local speed fits",flush=True)
with ThreadPoolExecutor(max_workers=4) as pool:
    data = list(pool.map(experiment,np.ndindex(2,8)))
scores = np.array(data).reshape(2,8,3,128,3,3,6,3)
np.savez_compressed("scores.npz",scores=scores)
limit = ndtri(.975)
records = []
for bi,k,pair,m,j in np.ndindex(2,3,3,3,6):
    ia,ib = edges[pair]
    rows = scores[bi,:,k,:,pair,m,j,:].reshape(-1,3)
    z,expect,sigma = rows[np.isfinite(rows[:,0])].T
    assert len(z)>0 and np.isfinite([z,expect,sigma]).all() and min(sigma)>0
    up = np.mean(ndtr(expect-limit))
    down = np.mean(ndtr(-expect-limit))
    if m==2 and j==3:
        np.testing.assert_allclose([up,down],.025,atol=1.e-10)
    records.append(dict(beam=bi+1,snr=obs.snrs[k],inner=nodes[ia],outer=nodes[ib],
        method=("direct","image","known")[m],source=("gas","total","Q","null","total_cell","Q_cell")[j],
        valid=len(z),rise=sum(z>limit),fall=sum(z<-limit),unresolved=sum(abs(z)<=limit),
        p_rise=up,p_fall=down,p_positive=np.mean(ndtr(expect)),median_z=np.median(expect),
        median_sigma=np.median(sigma),offset=np.mean(z-expect),scatter=np.std(z-expect)))
write("sign",records)
print("M11B_SIGN_VERIFIED")
