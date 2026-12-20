"""Test the transport of a fixed m11b acceleration threshold across FIRE-2 gas distributions."""
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

sys.path.insert(0,".")
import observation as obs
from native import SI, frame, unit, write


hosts = ("m11b","m11c","m11d","m11e","m11h","m11q","m11v")
number = int(sys.argv[1])
host = hosts[number]
radii = np.arange(.75,10.5,.5)
pair = np.array([14,19])
np.testing.assert_array_equal(radii[pair],[7.75,10.25])
quality = {}
for h in (*hosts,"m11i"):
    rows = [t for t in obs.read("radii") if t["host"]==h]
    np.testing.assert_array_equal([float(t["r"]) for t in rows],radii)
    quality[h] = np.array([int(t["eligible"]) for t in rows],bool)
    assert quality[h][pair].all()==(h!="m11i")
eligible = quality[host]
if number==0:
    np.testing.assert_array_equal(eligible,obs.valid)
    with np.load("scores.npz",allow_pickle=False) as prev:
        old = prev["scores"][:,:,1:,:,1,1,:4,:]
    source = obs.read("trials")
    trial = {(int(t["beam"]),int(t["angle"]),int(t["snr"]),int(t["trial"])):t for t in source}
special = host in ("m11q","m11c","m11v")
profile = [t for t in obs.read(host if special else "core") if t.get("halo",host)==host and t["n"]=="512"]
np.testing.assert_array_equal([float(t.get("R",t.get("radius"))) for t in profile],obs.radii[1:])
curves = [np.sqrt(obs.radii*np.array([0.]+[float(t[name]) for t in profile])/SI) for name in ("total","Q")]
with np.load(host+".npz",allow_pickle=False) as data:
    gas = data["gas"]
normal = frame(gas,10.)
first = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
pos = gas[:,:3]
weights = gas[:,3]*gas[:,7]
s,c = np.sin(np.pi/3),np.cos(np.pi/3)
archive = [t for t in obs.read("rotation") if t["host"]==host]
views = {(int(t["angle"]),int(float(t["beam"]))):t for t in
         obs.read(host+"_views" if special else "oldviews") if t.get("halo",host)==host
         and float(t.get("pixel",.1))==.1 and float(t["beam"]) in (1,2)}


def project(angle,beam,blur):
    a = np.radians(angle)
    X = np.cos(a)*first+np.sin(a)*np.cross(normal,first)
    Y = np.cross(normal,X)
    u,v = pos@X,pos@Y
    R = np.hypot(u,v)
    factor = s*u/np.maximum(R,1.e-12)
    i,j = [np.floor(t/obs.dx+obs.n/2).astype(int) for t in (u,pos@(c*Y-s*normal))]
    assert min(i.min(),j.min())>=0 and max(i.max(),j.max())<obs.n
    def image(value):
        plane = np.bincount(i*obs.n+j,weights=weights*value,minlength=obs.n**2)
        return blur(plane.reshape(obs.n,obs.n))
    flux = image(1.)
    direction = int(views[angle,beam]["direction"])
    gasmap = image((gas[:,4:7]@(s*Y+c*normal))*direction)
    null = image(55.*factor*np.sqrt(R/9.))
    ims = np.stack([gasmap,*(image(factor*np.interp(R,obs.radii,v)) for v in curves),
                    null,null*(40./55.),null*(70./55.)])
    r,f = obs.disc(obs.x,obs.y,60.,0.)
    oldrows = [t for t in archive if int(t["angle"])==angle and int(t["beam"])==beam]
    assert len(oldrows)==6
    for t in oldrows:
        select = np.abs(r-float(t["r"]))<.25
        x = f[select]
        np.testing.assert_allclose(ims[:3,select]@x/(flux[select]@(x*x)),
                                   [float(t[k]) for k in ("gas","total","Q")],rtol=0.,atol=1.e-7)
    return flux,ims


def setup(geom,blur,norm):
    r,f = obs.disc(obs.x,obs.y,*geom)
    pick = (r>=.5)&(r<10.5)
    ring = np.floor(2*r[pick]).astype(int)-1
    h = f[pick]
    def valid(light):
        def add(values):
            return np.bincount(ring,weights=values,minlength=20)
        a = light[pick]
        mass,side,den = add(a),add(a*(h>0)),add(a*h*h)
        use = eligible&(mass>=.01*mass.sum())&(side>=.2*mass)&(side<=.8*mass)&(den>0.)
        return mass.sum()>0 and use.sum()>=5 and use[pair].all()
    def matrix():
        masks = np.zeros((2,*r.shape))
        masks[:,pick] = (ring==pair[:,None])*h
        # Four sky weights for two first moments and two flux denominators.
        adj = blur(np.concatenate([masks,masks*f])).reshape(4,-1)
        gram = (adj@adj.T)/(norm*norm)
        return masks.reshape(2,-1),gram[:2,:2],gram[2:,2:]
    return valid,matrix,f,np.sqrt(r/9.)


def reduce(light,noise,ims,blur,eps,window,cache):
    valid,matrix,f,root = window
    if not valid(light):
        return None
    if not cache:
        cache.append(matrix())
    W,C,E = cache[0]
    den = W@(f*light).ravel()
    src = np.maximum(light,0.)
    shape = (W@blur(src*f*root).ravel())/(W@(blur(src)*f).ravel())
    assert np.all(shape>0)
    ratio = shape[1]/shape[0]
    g = np.array([-ratio,1.])/den
    noise1 = eps*obs.line_scale
    sigma = noise1*np.sqrt(g@C@g)
    force = ims.reshape(6,-1)@W.T
    values = force+noise1*(W@noise.ravel())
    expectation = (force@g)/sigma
    z = (values@g)/sigma
    # Least squares for a common velocity scale under the null.
    amp = ((values/den)@shape)/(shape@shape)
    d = g*shape
    sigma_both = np.hypot(sigma,eps*amp*np.sqrt(d@E@d))
    return np.stack([z,expectation,np.full(6,sigma),z*sigma/sigma_both,sigma_both,amp],axis=1)

def run(key):
    bi,ai = key
    beam,angle = bi+1,45*ai
    blur,norm,_ = obs.kernel(beam)
    flux,ims = project(angle,beam,blur)
    fixed = setup((60.,0.),blur,norm)
    cache = []
    rng = np.random.default_rng(401900+angle+1000*beam+1000000*number)
    result = np.full((2,128,2,6,6),np.nan)
    geometry = np.full((2,128,2),np.nan)
    for j in range(128):
        z,t = blur(rng.standard_normal((2,obs.n,obs.n)))/norm
        for k,snr in enumerate((30,100)):
            eps = flux.max()/snr
            light = flux+eps*z
            geom = obs.inclination(light,beam/2.354820045)
            known = reduce(light,t,ims,blur,eps,fixed,cache)
            if known is not None:
                result[k,j,1] = known
            if geom is None or not (20<=geom[0]<=80):
                continue
            geometry[k,j] = geom
            recovered = reduce(light,t,ims,blur,eps,setup(geom,blur,norm),[])
            if recovered is not None:
                result[k,j,0] = recovered
    if number==0:
        np.testing.assert_allclose(result[:,:,0,:4,:3],old[bi,ai],rtol=0.,atol=1.e-8,equal_nan=True)
    print(host,angle,beam,np.isfinite(result[:,:,:,0,0]).sum(),flush=True)
    return result,geometry


with ThreadPoolExecutor(max_workers=4) as pool:
    out = list(pool.map(run,np.ndindex(2,8)))
scores = np.array([a for a,_ in out]).reshape(2,8,2,128,2,6,6)
geom = np.array([a for _,a in out]).reshape(2,8,2,128,2,2)
assert np.isfinite(scores).all(axis=(-2,-1)).any()
assert np.array_equal(np.isnan(scores).all(axis=(-2,-1)),~np.isfinite(scores).all(axis=(-2,-1)))
np.savez_compressed("trials_out.npz",host=host,scores=scores,geom=geom)
rows = []
for bi,ai,k,mode in np.ndindex(2,8,2,2):
    t = views[45*ai,bi+1]
    data = scores[bi,ai,k,:,mode,3,:]
    keep = np.isfinite(data[:,0])
    rows.append(dict(host=host,angle=ai*45,beam=bi+1,snr=(30,100)[k],geometry=("image","fixed")[mode],
                     regular=t["regular"],valid=keep.sum(),rise=sum(data[keep,0]>1.95996398454),
                     fall=sum(data[keep,0]<-1.95996398454)))
write("support",rows)
print("FIRE_TRANSFER_SIGN_VERIFIED")
