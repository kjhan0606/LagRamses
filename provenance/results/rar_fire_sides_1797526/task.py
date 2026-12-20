"""Paired tests of projected noncircular motion in a 7.5 to 10.5 kpc annulus."""
import csv
import sys
import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, ".")
from native import frame, unit, SI, write


def read(name):
    with open(name+".csv") as stream:
        return list(csv.DictReader(stream))


n, dx = 440, .1
inc = np.pi/3
c, s = np.cos(inc), np.sin(inc)
axis = (np.arange(n)-(n-1)/2)*dx
sky = np.hypot(axis[:, None], axis[None, :]/c)
f = s*axis[:, None]/sky

azsin = s*(axis[None,:]/c)/sky
in_annulus = (sky>=7.5)&(sky<10.5)
weights = np.stack([f, abs(f), azsin])*in_annulus
norm = np.sqrt(np.mean(np.arange(-100.,101.,5.)**2))
def blur(a, width):
    return gaussian_filter(a, (0.,)*(a.ndim-2)+(width/(dx*2.354820045),)*2, mode="constant", truncate=4.)



def statistic(V, F):
    # Remove the best single rotation coefficient in the broad annulus.
    # Return two dimensionless residuals normalized to the projected rotation signal.
    return V[..., 1:]/V[..., :1]-F[..., 1:]/F[..., :1]


point = np.zeros((n,n))
point[n//2, n//2] = 1.
sigma1 = np.linalg.norm(blur(point,1.))
# Smooth one noisy map to 2 kpc. Its 1 kpc peak flux defines S/N.
def smooth(x):
    return blur(blur(x,np.sqrt(3)),1.)


K = smooth(np.stack([weights,weights*f])).reshape(2,3,-1)
cov = K@K.transpose(0,2,1)/sigma1**2
chol = np.linalg.cholesky(cov)
stats, cal = [], []
size = 16384
for h, host in enumerate(("m11b","m11c","m11v")):
    with np.load(host+".npz", allow_pickle=False) as dat:
        gas = dat["gas"]
    normal = frame(gas,10.)
    e = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
    table = [t for t in read(host+"_fields") if t["n"]=="512" and t.get("halo",host)==host]
    rr = np.r_[0., [float(t.get("radius",t.get("R"))) for t in table]]
    np.testing.assert_array_equal(rr,np.arange(161)/8)
    speeds = [np.sqrt(rr*np.r_[0., [float(t[k]) for t in table]]/SI) for k in ("total","Q")]
    w = gas[:,3]*gas[:,7]
    for angle in range(0,360,45):
        pa = np.deg2rad(angle)
        X = e*np.cos(pa)+np.cross(normal,e)*np.sin(pa)
        Y = np.cross(normal,X)
        p = gas[:,:3]
        u = p@X
        R = np.hypot(u,p@Y)
        ii,jj = [np.floor(t/dx+n/2).astype(int) for t in (u,p@(c*Y-s*normal))]
        def plane(t):
            return np.bincount(ii*n+jj, weights=w*t, minlength=n*n).reshape(n,n)
        flux = plane(1.)
        peak = blur(flux,1.).max()
        signals = [s*u*np.interp(R,rr,v)/np.maximum(R,1.e-12) for v in speeds]+[gas[:,4:7]@(s*Y+c*normal)]
        images = np.stack([plane(t) for t in signals]).reshape(3,-1)

        num = images@K[0].T
        den = K[1]@flux.ravel()
        assert num[:,0].min()>0 and den[0]>0
        # A pure projected rotation field proportional to f has zero residual
        # before smoothing, including arbitrary brightness asymmetry.
        expected = (weights*f*flux).sum(axis=(1,2))
        np.testing.assert_allclose(statistic(80*expected, expected), 0., atol=1.e-12)
        direct = (weights*smooth(images[2].reshape(n,n))).sum(axis=(1,2))
        np.testing.assert_allclose(direct,num[2],rtol=1.e-9,atol=1.e-5)
        for key, coeff, z in zip(("L","Q","gas"),num,statistic(num,den)):
            stats.append(dict(host=host,angle=angle,source=key,rotation=coeff[0]/den[0],side=z[0],sine=z[1]))
        seed = 7000310+1000*h+angle
        rng = np.random.default_rng(seed)
        z = rng.standard_normal((2,size,3))@chol.transpose(0,2,1)
        train = np.arange(size)<size//2
        for snr in (10,30,100,300,1000):
            sigma = peak/snr
            nobs = num[:,None]+norm*sigma*z[0]
            dobs = den+sigma*z[1]
            ok = (nobs[:,:,0].min(axis=0)>0)&(dobs[:,0]>0)
            assert (ok&train).sum()>1000 and (ok&~train).sum()>1000
            dc = statistic(nobs[:,ok],dobs[ok])
            fit = train[ok]
            for mode, ix in (("side",[0]),("sine",[1]),("both",[0,1])):
                reject = []
                info = dict(host=host,angle=angle,mode=mode,seed=seed,snr=snr,
                            train=int(fit.sum()),test=int((~fit).sum()))
                sample = dc[:,:,ix]
                for t,key in enumerate(("L","Q")):
                    mock = sample[t,fit]
                    mean = mock.mean(axis=0)
                    factor = np.linalg.cholesky(np.atleast_2d(np.cov(mock.T)))
                    def score(x):
                        u = (x-mean).reshape(-1,len(ix))
                        return np.sum(np.linalg.solve(factor,u.T)**2,axis=0).reshape(x.shape[:-1])
                    cut = np.quantile(score(mock),.95)
                    sel = score(sample[:,~fit])>cut
                    info[key+"_cut"] = cut
                    reject.append(sel)
                for key, rate in zip(("L","Q","gas"),np.mean(reject[0]&reject[1],axis=1)):
                    info["both_"+key] = rate
                cal.append(info)
    print(host,flush=True)
assert len(stats)==72 and len(cal)==360
write("moments",stats)
write("tests",cal)
summary = []
for host in ("m11b","m11c","m11v"):
    for snr in (10,30,100,300,1000):
        for mode in ("side","sine","both"):
            group = [t for t in cal if t["host"]==host and t["snr"]==snr and t["mode"]==mode]
            rates = [t["both_gas"] for t in group]
            summary.append(dict(host=host,snr=snr,mode=mode,median=np.median(rates),low=min(rates),high=max(rates),
                                min_test=min(t["test"] for t in group),
                                control_L=np.mean([t["both_L"] for t in group]),
                                control_Q=np.mean([t["both_Q"] for t in group])))
write("summary",summary)
print("FIRE_SIDES_VERIFIED")
