"""FIRE m11q as a withheld halo for the J124433 line profile experiment."""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.special import logsumexp

sys.path.insert(0,".")
from bank import N, templates, ins
from fixed import ARCSEC, KPC, G, nfw, read, write, PRIORS

def load(file):
    return np.load(file+".npz", allow_pickle=False)


def density(obs, library):
    # Equal prior for either rotation sign. Keep the data norm for
    # the absolute goodness-of-fit test at fixed noise covariance.
    values = []
    for model in library:
        power = .5*((obs**2).sum(1)[:,None]+(model**2).sum(1))
        cross = obs@model.T
        values.append(logsumexp(np.logaddexp(cross,-cross)-power,axis=1)-np.log(2*len(model)))
    return np.array(values).T


name = "WALLABY J124433-021916"
draw = load("DR1-draws")
order = json.loads(Path("DR1-contract.json").read_text())["candidate_order"]
host = json.loads(Path("host.json").read_text())
assert host["run"].split("_")[0]=="m11q"
forces,bank,ops,screen = map(load,("force","bank","operator","screened"))
sphere,planes = load("enclosed"),load("rings")
rgrid = sphere["radius"]
assert rgrid[-1]>=20 and not sphere["coarse_count"].any()
np.testing.assert_array_equal(rgrid,planes["radius"])
assert list(planes["normals"])==["short","middle","long"]
for j in range(3):
    np.testing.assert_allclose(planes["equivalent"][j,0],sphere["dm_mass"],rtol=1.e-10)
profiles = {"monopole":sphere["dm_mass"]}
for ell in (32,16):
    ix, = np.flatnonzero(planes["order"]==ell)
    for j,axis in enumerate(planes["normals"]):
        profiles[f"{axis}{ell}"] = planes["equivalent"][j,ix]
truths = ["QUMOND","NFW",*profiles]
radial,radius,view,intensity,slope,adj,dv = [ops[k+"4"] for k in
    ("radial","radius","view","intensity","slope","adj","dv")]
assert adj.shape==(3,len(radial)) and radial.max()<=forces["radius"][-1]
half, = {float(r["half_width"]) for r in read("contributions") if r["name"]==name and r["policy"]=="cover"}
_,grid,tables = templates(float(dv),half)
rng = np.random.default_rng(20261220)
sigmas = rng.choice(ins.SIGMAS,4096)
offset = rng.normal(0.,5.,4096)
C = bank["4_autocorrelation_hanning"]
assert C.shape==(21,21)
L = np.linalg.cholesky(C)
Ntot = 2*N
rng = np.random.default_rng(214330)
noise = rng.normal(size=(Ntot,len(C)))@L.T
sign = rng.choice([-1.,1.],(Ntot,1))
storage,limits,rates,paired = {},[],[],[]
for prior in PRIORS:
    key = "4_"+prior
    print(prior,flush=True)
    prefix = f"candidate{order.index(name)}_{prior}_"
    raw = bank[key+"_indices"]
    assert len(np.unique(raw))==len(raw)==Ntot
    d,h,c = [draw[prefix+k][raw] for k in ("distance_mpc","halo_mass_msun","concentration")]
    star, = [float(r["enclosed_stellar_mass_per_DA_Mpc2"]) for r in read("stellar")
             if r["name"]==name and r["prior"]==prior and r["template_lines"]=="1"]
    mass = abs(np.log10(star*d*d/host["Mstar90"]))<=.3
    # Restrict the physical test to clean radii and matched stellar masses.
    # Training needs no FIRE force. The controls use identical evaluation draws.
    matched = mass & (d*radius.max()*1.e3/ARCSEC<=20.)
    b,q = [np.interp(radial,np.r_[0.,forces["radius"]],np.r_[0.,a])*KPC/1.e6
           for a in forces[key+"_fine"]]
    base = screen[key][0].reshape(2,Ntot,-1)
    signal = np.full((len(truths),Ntot,len(C)),np.nan)
    signal[:2] = base
    error,peak,minimum,maximum = 0.,0.,np.inf,0.
    slot = np.arange(Ntot)
    train = np.flatnonzero(matched & (slot<N))
    cal = np.flatnonzero(matched & (slot>=N) & (slot<N+N//2))
    keep = matched & (slot>=N+N//2)
    proposed = keep.sum()
    for t in np.flatnonzero(keep):
        idx = raw[t]
        s = sigmas[idx]
        r = d[t]*radius*1.e3/ARCSEC
        assert r.min()>=rgrid[0] and r.max()<=20., (r.min(),rgrid[0],r.max())
        minimum,maximum = min(minimum,r.min()),max(maximum,r.max())
        all_v2 = [r*q,r*b+nfw(h[t:t+1],c[t:t+1],r[None])[0]]
        all_v2 += [r*b+G*np.interp(r,rgrid,v)/r for v in profiles.values()]
        v2 = np.stack(all_v2)+s**2*slope
        assert np.isfinite(v2).all() and v2[:2].min()>0
        if v2.min()<=0:
            keep[t]=False
            continue
        v = np.sqrt(v2)*view+offset[idx]
        reach = abs(v).max()+6*s+2*dv
        peak = max(peak,reach)
        if reach>half:
            keep[t]=False
            continue
        j = np.floor((v-grid[0])/.125).astype(int)
        assert j.min()>=0 and j.max()+1<len(grid)
        table = tables[s]
        z = table[j]+(table[j+1]-table[j])*((v-grid[j])/.125)[...,None]
        flat = (adj@z).reshape(len(truths),-1)
        error = max(error,abs(flat[:2]-base[:,t]).max())
        signal[2:,t] = flat[2:]
    assert error<1.e-8
    test = np.flatnonzero(keep)
    print(len(train),len(cal),len(test),flush=True)
    assert min(map(len,(train,cal,test)))>=80
    limits.append(dict(prior=prior,mass=int(mass.sum()),supported=int(matched.sum()),proposed_test=int(proposed),
                       train=len(train),cal=len(cal),test=len(test),half_width=half,
                       peak_extent=peak,min_kpc=minimum,max_kpc=maximum,max_bank_error=error))
    storage[prior+"_test"] = raw[test]
    storage[prior+"_cal"] = raw[cal]
    storage[prior+"_train"] = raw[train]
    for library,ids in (("matched",train),("all",np.arange(N))):
        # Broad and matched fits see identical held-out injections.
        assert not np.intersect1d(raw[ids],raw[np.r_[cal,test]]).size
        hit = {}
        for feature,cols in (("moment",np.arange(0,21,7)),("lines",np.arange(21)),("outer",np.arange(7,21))):
            inv = np.linalg.inv(np.linalg.cholesky(C[np.ix_(cols,cols)]))
            lib = base[:,ids][:,:,cols]@inv.T
            def score(ii,count):
                obs = (signal[:count,ii]*sign[ii]+noise[ii])[:,:,cols]@inv.T
                return density(obs.reshape(-1,len(cols)),lib).reshape(count,len(ii),2)
            ref, obs = score(cal,2),score(test,len(truths))
            assert np.isfinite(obs).all() and np.isfinite(ref).all()
            ratio = obs[:,:,0]-obs[:,:,1]
            bad = []
            for g in range(2):
                rank = np.searchsorted(np.sort(ref[g,:,g]),obs[:,:,g],side="right")
                bad.append((1+rank)/(len(cal)+1)<=.05)
            fail = bad[0] & bad[1]
            strong = ratio>=np.log(10.)
            other = ratio<=-np.log(10.)
            hit[feature] = strong, strong & ~bad[0], fail
            label = "_".join((prior,library,feature))
            storage[label+"_cal_scores"] = ref
            storage[label+"_scores"] = obs
            for k,truth in enumerate(truths):
                rates.append(dict(prior=prior,library=library,feature=feature,truth=truth,n=len(test),
                    prefer_Q=(ratio[k]>0).mean(),strong_Q=strong[k].mean(),strong_NFW=other[k].mean(),
                    acceptable_Q=(strong[k]&~bad[0][k]).mean(),reject_both=fail[k].mean(),
                    median_log_ratio=np.median(ratio[k])))
        for j,metric in enumerate(("strong_Q","acceptable_Q","reject_both")):
            a,b = hit["moment"][j],hit["lines"][j]
            for k,truth in enumerate(truths):
                delta = b[k].astype(float)-a[k]
                paired.append(dict(prior=prior,library=library,truth=truth,metric=metric,n=len(test),
                    enter=(b[k]&~a[k]).sum(),leave=(a[k]&~b[k]).sum(),
                    change=delta.mean(),paired_se=delta.std(ddof=1)/np.sqrt(len(delta))))
write("limits",limits)
write("rates",rates)
write("paired",paired)
np.savez_compressed("scores.npz",truths=truths,**storage)
print("DONOR_SPECTRA_VERIFIED")
