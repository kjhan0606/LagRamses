"""Can two nested beams flag gas motions when both maps contain the same noise?"""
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
radii = np.array([7.75, 8.25, 9.75, 10.25])
i, j = [0, 0, 1], [2, 3, 3]
ell = np.log10(radii[j]/radii[i])
m = np.floor(2*sky)[None] == np.floor(2*radii)[:, None, None]
kernel = np.stack([m*f, m*f*f])  # moment one numerator, moment zero denominator
norm = np.sqrt(np.mean(np.arange(-100.,101.,5.)**2))


def blur(a, width):
    return gaussian_filter(a, (0.,)*(a.ndim-2)+(width/(dx*2.354820045),)*2, mode="constant", truncate=4.)


def contrast(v):
    return 2*np.log10(v[..., j]/v[..., i])-ell


def rms(a):
    return np.sqrt(np.mean(a*a))


# The second map is a smoothed copy of the first. Build the covariance on
# the underlying white pixel grid by applying the two adjoint kernels.
low = blur(kernel, 1.)
wide = blur(blur(kernel, np.sqrt(3)), 1.)
direct = blur(kernel, 2.)
pair = np.stack([low, wide], axis=1)
point = np.zeros((n,n))
point[n//2, n//2] = 1.
sigma1 = np.linalg.norm(blur(point, 1.))
sigma2 = np.linalg.norm(blur(blur(point, 1.), np.sqrt(3)))
assert abs(sigma2/sigma1-.5)<.001
K = pair.reshape(2,8,-1)/sigma1
cov = K@K.transpose(0,2,1)
chol = np.linalg.cholesky(cov)
rng = np.random.default_rng(879601)
probe = rng.normal(size=(n,n))
a = blur(probe, 1.)
b = blur(a, np.sqrt(3))
for k, im in enumerate([a,b]):
    np.testing.assert_allclose((pair[:,k]*probe).sum(axis=(2,3)), (kernel*im).sum(axis=(2,3)),
                               atol=1.e-10, rtol=0)
pilot = {(t["host"],int(t["angle"])):t for t in read("paired")}
cal, checks = [], []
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
        num = (images@pair[0].reshape(8,-1).T).reshape(3,2,4)
        den = (pair[1].reshape(8,-1)@flux.ravel()).reshape(2,4)
        assert den.min()>0 and num.min()>0
        D = contrast(num/den)
        D2 = contrast((images@direct[0].reshape(4,-1).T)/(direct[1].reshape(4,-1)@flux.ravel()))
        change = D[:,1]-D[:,0]
        direct_change = D2-D[:,0]
        ref = pilot[host,angle]
        target = [rms(direct_change[2]-direct_change[t]) for t in range(2)]
        np.testing.assert_allclose(target,[float(ref[k]) for k in ("total_change","Q_change")],
                                   rtol=0,atol=1.e-10)
        checks.append(dict(host=host,angle=angle,peak=peak,beam_error=np.max(abs(D2-D[:,1])),
                           sep=rms(D[0,1]-D[1,1]),delta_L=rms(change[2]-change[0]),
                           delta_Q=rms(change[2]-change[1]),noise_ratio=sigma2/sigma1))
        seed = 4000100+1000*h+angle
        rng = np.random.default_rng(seed)
        z = (rng.standard_normal((2,size,8))@chol.transpose(0,2,1)).reshape(2,size,2,4)
        train = np.arange(size)<size//2
        for snr in (10,30,100,300,1000):
            sigma = peak/snr
            nobs = num[:,None]+norm*sigma*z[0]
            dobs = den+sigma*z[1]
            ok = (nobs.min(axis=(0,2,3))>0)&(dobs.min(axis=(1,2))>0)
            assert (ok&train).sum()>1000 and (ok&~train).sum()>1000
            dc = np.diff(contrast(nobs[:,ok]/dobs[ok]),axis=2)[:,:,0]
            fit = train[ok]
            reject = []
            info = dict(host=host,angle=angle,seed=seed,snr=snr,train=int(fit.sum()),test=int((~fit).sum()))
            for t,key in enumerate(("L","Q")):
                mock = dc[t,fit]
                mean = mock.mean(axis=0)
                factor = np.linalg.cholesky(np.cov(mock.T))
                def score(x):
                    return np.sum(np.linalg.solve(factor,(x-mean).reshape(-1,3).T)**2,axis=0).reshape(x.shape[:-1])
                cut = np.quantile(score(mock),.95)
                sel = score(dc[:,~fit])>cut
                info[key+"_cut"] = cut
                info[key+"_false"] = sel[t].mean()
                info[key+"_gas"] = sel[2].mean()
                reject.append(sel)
            for key, rate in zip(("L","Q","gas"),np.mean(reject[0]&reject[1],axis=1)):
                info["both_"+key] = rate
            cal.append(info)
    print(host,flush=True)
assert len(checks)==24 and len(cal)==120
write("controls",checks)
write("tests",cal)
summary = []
for host in ("m11b","m11c","m11v"):
    for snr in (10,30,100,300,1000):
        group = [t for t in cal if t["host"]==host and t["snr"]==snr]
        rates = [t["both_gas"] for t in group]
        summary.append(dict(host=host,snr=snr,median=np.median(rates),low=min(rates),high=max(rates),
                            min_test=min(t["test"] for t in group),
                            control_L=np.mean([t["both_L"] for t in group]),
                            control_Q=np.mean([t["both_Q"] for t in group])))
write("summary",summary)
print("FIRE_NESTED_VERIFIED")
