"""Separate position angle and inclination errors on the same m11d images."""
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.special import ndtr

sys.path.insert(0,".")
from transfer import obs, project, setup, reduce, number, host, write

assert number==2 and host=="m11d"
with np.load("trials_out.npz",allow_pickle=False) as f:
    old,estimated = f["scores"][:,:,1],f["geom"][:,:,1]
cuts = {int(t["beam"]):(float(t["lo"]),float(t["hi"])) for t in obs.read("thresholds") if t["snr"]=="100"}


def run(key):
    bi,ai = key
    beam,angle = bi+1,45*ai
    blur,norm,_ = obs.kernel(beam)
    flux,ims = project(angle,beam,blur)
    rng = np.random.default_rng(401900+angle+1000*beam+1000000*number)
    result = np.full((128,4,6,6),np.nan)
    eps = flux.max()/100
    fixed = setup((60.,0.),blur,norm)
    cache = []
    for j in range(128):
        z,t = blur(rng.standard_normal((2,obs.n,obs.n)))/norm
        light = flux+eps*z
        geom = obs.inclination(light,beam/2.354820045)
        both = reduce(light,t,ims,blur,eps,fixed,cache)
        if both is not None:
            result[j,3] = both
        if geom is None or not (20<=geom[0]<=80):
            continue
        np.testing.assert_allclose(geom,estimated[bi,ai,j],rtol=0.,atol=1.e-9)
        for k,orientation in enumerate((geom,(60.,geom[1]),(geom[0],0.))):
            fit = reduce(light,t,ims,blur,eps,setup(orientation,blur,norm),[])
            if fit is not None:
                result[j,k] = fit
    np.testing.assert_allclose(result[:,[0,3]],old[bi,ai],rtol=1.e-10,atol=1.e-9,equal_nan=True)
    print("verified",beam,angle,flush=True)
    return result


with ThreadPoolExecutor(max_workers=4) as pool:
    cube = np.array(list(pool.map(run,np.ndindex(2,8)))).reshape(2,8,128,4,6,6)
rows = []
for bi in range(2):
    lo,hi = cuts[bi+1]
    for index in range(9):
        data = cube[bi].reshape(-1,4,6,6) if index==8 else cube[bi,index]
        valid = np.isfinite(data[:,:,3,0])
        for subset in ("common","available"):
            for mode,label in enumerate(("fit","inclination_known","pa_known","both_known")):
                keep = valid.all(axis=1) if subset=="common" else valid[:,mode]
                for source,name in enumerate(("gas","total","Q","null55")):
                    mu = data[keep,mode,source,1]
                    up,down = (ndtr(mu-hi).mean(),ndtr(lo-mu).mean()) if len(mu) else (None,None)
                    rows.append(dict(beam=bi+1,angle=index*45 if index<8 else "all",sample=subset,
                                     geometry=label,source=name,n=len(mu),rise=up,fall=down,
                                     either=up+down if len(mu) else None))
                    if index==8 and name=="null55":
                        print(bi+1,subset,label,len(mu),round((up+down)*100,3))
write("orientation",rows)
print("M11D_ORIENTATION_VERIFIED")
