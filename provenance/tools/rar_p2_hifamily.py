"""Marginalize three intrabeam profiles using matched mock surveys. No observed kinematics."""
import sys
import numpy as np

sys.path.insert(0, ".")
from stress import density, N, PRIORS

bank, sky, ring, free, old, held = [
    np.load(f+".npz", allow_pickle=False)
    for f in ("bank","screened","conditional","mixtures","original","held")
]
# axes: field, prior, fit family, injected profile, true structure, fit structure,
# injected gravity, draw (first half calibration), fitted gravity
lp = np.full((6,2,2,5,2,2,2,N,2), np.nan)
n = N//2
assert N == 1024
for i in range(1,7):
    print(i,flush=True)
    C = bank[f"{i}_autocorrelation_hanning"]
    dim = len(C)
    inv = np.linalg.inv(np.linalg.cholesky(C))
    np.testing.assert_allclose(inv@C@inv.T,np.eye(dim),atol=1.e-9)
    rng = np.random.default_rng(874162+i)
    sign = rng.choice([-1.,1.],size=(N,1))
    noise = rng.normal(size=(N,dim))
    # Common velocity signs, likelihoods and noise for all interventions.
    splits = [set() for _ in range(3)]
    for p,prior in enumerate(PRIORS):
        key = f"{i}_{prior}"
        ids = bank[key+"_indices"]
        assert np.unique(ids).size == 2*N
        assert not set(ids[N:N+n]).intersection(ids[N+n:])
        for a,b,part in zip((0,N,N+n),(N,N+n,2*N),splits,strict=True):
            part.update(ids[a:b])
        def whiten(y):
            return y.reshape(2,2,2*N,dim)@inv.T
        profiles = [whiten(y) for y in (sky[key],ring[key][1],free[key+"_8"],ring[key][0],free[key+"_1"])]
        dest = lp[i-1,p]
        for t,profile in enumerate(profiles):
            for s in range(2):
                obs = profile[s,:,N:]*sign+noise
                for fit in range(2):
                    scores = [density(obs,y[fit,:,:N]) for y in profiles[:3]]
                    two = np.logaddexp(*scores[:2])
                    dest[0,t,s,fit] = two-np.log(2.)
                    dest[1,t,s,fit] = np.logaddexp(two,scores[2])-np.log(3.)
        # Reconstruct both calibration endpoints and all five evaluation cases.
        np.testing.assert_allclose(dest[0,:2,:,:,:,:n],old["ends"][i,p],atol=1.e-8,rtol=0)
        for t,arr,case in [(0,held,1),(1,old,3),(2,held,3),(3,old,2),(4,held,2)]:
            np.testing.assert_allclose(dest[0,t,:,:,:,n:],arr["lp"][i,p,2,case],atol=1.e-8,rtol=0)
    print("Cross-prior overlap between calibration and evaluation", len(splits[1] & splits[2]),flush=True)
    for a,b in [(0,1),(0,2)]:
        assert splits[a].isdisjoint(splits[b])
assert np.isfinite(lp).all()
np.savez_compressed("family.npz",lp=lp)
print("HI_FAMILY_VERIFIED")
