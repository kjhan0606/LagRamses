"""One and two Gaussian fits to independently beam-matched DDO 168 spectra."""
import sys
from pathlib import Path
from multiprocessing import Pool
import numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter1d
from ddo168_spectra import extract
from ddo168_moments import PA,SCALE,write_table


def line(x,p):
    a,c,w = p.reshape(-1,3).T
    z = (x[:,None]-c)/w
    g = np.exp(-.5*z*z)
    d = g*a*z/w
    return (g*a).sum(1),np.stack([g,d,d*z],axis=2).reshape(len(x),-1)


def solve(x,y,p):
    n = len(p)//3
    return least_squares(lambda q:line(x,q)[0]-y,p,jac=lambda q:line(x,q)[1],
                         bounds=([0,105,2.6]*n,[np.inf,279,28]*n),
                         max_nfev=80,ftol=1e-6,gtol=1e-6,xtol=1e-7)


def estimate(args):
    x,y = args
    j = gaussian_filter1d(y,1).argmax()
    c = np.clip(x[j],106,278)
    one = solve(x,y,[max(y[j],1),c,9])
    a,c,w = one.x
    k = gaussian_filter1d(-one.fun,1).argmax()
    seeds = [[a,c,w,max(1,-one.fun[k]),np.clip(x[k],106,278),6],
             [.65*a,max(105,c-.65*w),.7*w,.65*a,min(279,c+.65*w),.7*w]]
    seeds[1][2] = seeds[1][5] = max(3,.7*w)
    trials = [solve(x,y,p) for p in seeds]
    two = min(trials,key=lambda t:(not t.success,t.cost))
    gain = 2*(one.cost-two.cost)-3*np.log(len(x))
    return np.r_[one.x,two.x,gain,float(one.success),float(two.success),2*one.cost,2*two.cost]


def classify(p,threshold=10):
    single = p[:,:3]
    pair = p[:,3:9].reshape(-1,2,3)
    a,c,w = pair.transpose(2,0,1)
    use = (p[:,10]>0)&(single[:,0]>=4)&(single[:,2]>2.61)&(single[:,2]<27.99)
    good = (p[:,11]>0)&(p[:,9]>threshold)&use
    resolved = good&(a.min(1)>=4)&(w.min(1)>2.61)&(w.max(1)<27.99)&(np.abs(c[:,0]-c[:,1])>=w.mean(1))
    return use,good,resolved


if __name__=='__main__':
    base,out,src = map(Path,sys.argv[1:])
    out.mkdir()
    vel,common,X,Y,spectra = extract(src)
    # Four offset grids on the native 1.5 arcsec lattice. Preserve empty positions.
    u = (X*np.sin(PA)+Y*np.cos(PA))/(1.5*SCALE)
    v = (X*np.cos(PA)-Y*np.sin(PA))/(1.5*SCALE)
    ix,iy = [np.rint(z-z.min()).astype(int)%6 for z in (u,v)]
    phase = ix//3+2*(iy//3)
    grid = (ix%3==0)&(iy%3==0)
    band = abs(vel-192)<88
    x = vel[band]
    P = np.zeros((2,grid.sum(),14))
    records = []
    with Pool(4) as pool:
        for k,(name,z) in enumerate(zip(('NA','R'),spectra)):
            fitted = np.array(pool.map(estimate,[(x,y) for y in z[band][:,grid&common].T],chunksize=12))
            assert np.isfinite(fitted).all()
            P[k,common[grid]] = fitted
            use,good,resolved = classify(fitted)
            records.append(dict(map=name,attempted=len(fitted),single_ok=use.sum(),gain=good.sum(),
                                resolved=resolved.sum(),ambiguous=(good&~resolved).sum(),
                                failed_one=sum(fitted[:,10]==0),failed_two=sum(fitted[:,11]==0)))
            print(records[-1],flush=True)
    np.savez_compressed(out/'fits.npz',x=X[grid],y=Y[grid],phase=phase[grid],common=common[grid],
                        params=P,velocity=x)
    write_table(out/'summary.csv',records)
