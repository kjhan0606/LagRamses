"""Matched pairs of withheld FIRE haloes for the J124433 line profile experiment."""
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


contrast = None
if sys.argv[1:]==["contrast"]:
    import contrast
elif len(sys.argv)!=1:
    raise ValueError("expected no arguments or contrast")

name = "WALLABY J124433-021916"
draw = load("DR1-draws")
order = json.loads(Path("DR1-contract.json").read_text())["candidate_order"]
host = json.loads(Path("host.json").read_text())
assert host["run"].split("_")[0]=="m11q"
forces,bank,ops,screen = map(load,("force","bank","operator","screened"))
rgrid = np.arange(1,2001)/100.
profiles,stars = {},{}
for name_id in ("m11q","m11i","m11e"):
    meta = host if name_id=="m11q" else json.loads(Path(name_id+".json").read_text())
    assert meta["run"].split("_")[0]==name_id
    stars[name_id] = meta["Mstar90"]
    data = load("enclosed" if name_id=="m11q" else name_id)
    np.testing.assert_array_equal(rgrid,data["radius"][:2000])
    assert not data["coarse_count"][:2000].any()
    profiles[name_id] = data["dm_mass"][:2000]
    assert np.all(np.diff(profiles[name_id])>=0)
replay = load("check")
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
storage,limits,rates,checks = {},[],[],[]
sets = ((2,), (2,3), (2,4), (3,4), (2,3,4))
slot = np.arange(Ntot)
splits = (slot<N, (slot>=N)&(slot<N+N//2), slot>=N+N//2)
features = {"moment":np.arange(0,21,7),"lines":np.arange(21),"outer":np.arange(7,21)}
for prior in PRIORS:
    key = "4_"+prior
    print(prior,flush=True)
    prefix = f"candidate{order.index(name)}_{prior}_"
    raw = bank[key+"_indices"]
    assert len(np.unique(raw))==len(raw)==Ntot
    d,h,c = [draw[prefix+k][raw] for k in ("distance_mpc","halo_mass_msun","concentration")]
    star, = [float(r["enclosed_stellar_mass_per_DA_Mpc2"]) for r in read("stellar")
             if r["name"]==name and r["prior"]==prior and r["template_lines"]=="1"]
    mass = {i:abs(np.log10(star*d*d/stars[truths[i]]))<=.3 for i in (2,3,4)}
    radial_cut = d*radius.max()*1.e3/ARCSEC<=20.
    b,q = [np.interp(radial,np.r_[0.,forces["radius"]],np.r_[0.,a])*KPC/1.e6
           for a in forces[key+"_fine"]]
    base = screen[key][0].reshape(2,Ntot,-1)
    signal = np.full((len(truths),Ntot,len(C)),np.nan)
    signal[:2] = base
    error = 0.
    if contrast:
        smooth = np.full((len(truths),2,Ntot,len(C)),np.nan)
    # Check support separately. A failure in a third halo must never
    # change which realizations of a pair enter training or testing.
    valid = np.zeros((len(truths),Ntot),bool)
    for t in np.flatnonzero(radial_cut & (mass[2] | (mass[3]&mass[4]))):
        idx = raw[t]
        s = sigmas[idx]
        r = d[t]*radius*1.e3/ARCSEC
        assert r.min()>=rgrid[0] and r.max()<=20., (r.min(),rgrid[0],r.max())
        all_v2 = [r*q,r*b+nfw(h[t:t+1],c[t:t+1],r[None])[0]]
        all_v2 += [r*b+G*np.interp(r,rgrid,v)/r for v in profiles.values()]
        v2 = np.stack(all_v2)+s**2*slope
        assert np.isfinite(v2).all() and v2[:2].min()>0
        v = np.sqrt(np.maximum(v2,0.))*view+offset[idx]
        reach = abs(v).max(axis=1)+6*s+2*dv
        valid[:,t] = (v2.min(axis=1)>0)&(reach<=half)
        assert valid[:2,t].all()
        v[~valid[:,t]] = 0.
        j = np.floor((v-grid[0])/.125).astype(int)
        assert j.min()>=0 and j.max()+1<len(grid)
        table = tables[s]
        z = table[j]+(table[j+1]-table[j])*((v-grid[j])/.125)[...,None]
        flat = (adj@z).reshape(len(truths),-1)
        error = max(error,abs(flat[:2]-base[:,t]).max())
        signal[2:,t] = flat[2:]
        if contrast:
            contrast.build(smooth,t,v2,valid[:,t],intensity,radial,view,offset[idx],
                           s,half,dv,grid,table,adj,screen[key][1,:,t])
    assert error<1.e-8
    for donors in sets:
        sample = "_".join(truths[j] for j in donors)
        group = [0,1,*donors]
        pre = radial_cut & np.logical_and.reduce([mass[j] for j in donors])
        support = pre & valid[group].all(axis=0)
        train,cal,test = [np.flatnonzero(support & part) for part in splits]
        print(prior,sample,len(train),len(cal),len(test),flush=True)
        ok = min(len(train),len(cal),len(test))>=40
        limits.append(dict(prior=prior,sample=sample,proposed=pre.sum(),supported=support.sum(),
                           train=len(train),cal=len(cal),test=len(test),score=int(ok),max_error=error))
        if not ok:
            continue
        prefix = prior+"_"+sample
        for label,ix in zip(("train","cal","test"),(train,cal,test)):
            storage[prefix+"_"+label] = raw[ix]
            if len(donors)==1:
                np.testing.assert_array_equal(raw[ix],replay[prior+"_"+label])
        assert len(np.unique(raw[np.r_[train,cal,test]]))==support.sum()
        for feature,cols in features.items():
            inv = np.linalg.inv(np.linalg.cholesky(C[np.ix_(cols,cols)]))
            lib = signal[group][:,train][:,:,cols]@inv.T
            def score(ii):
                obs = (signal[group][:,ii]*sign[ii]+noise[ii])[:,:,cols]@inv.T
                return density(obs.reshape(-1,len(cols)),lib).reshape(len(group),len(ii),len(group))
            ref, obs = score(cal),score(test)
            assert np.isfinite(ref).all() and np.isfinite(obs).all()
            if len(donors)==1:
                prev = prior+"_matched_"+feature
                err = max(abs(obs[:,:,:2]-replay[prev+"_scores"][:3]).max(),
                          abs(ref[:2,:,:2]-replay[prev+"_cal_scores"]).max())
                assert err<1.e-7,err
                checks.append(dict(prior=prior,feature=feature,max_score_error=err))
                continue
            storage[prefix+"_"+feature+"_cal_scores"] = ref
            storage[prefix+"_"+feature+"_scores"] = obs
            if contrast:
                contrast.compare(prefix,group,feature,inv,cols,train,cal,test,signal,smooth,
                                 sign,noise,density,ref,obs,truths)
            bad = []
            for g in range(len(group)):
                rank = np.searchsorted(np.sort(ref[g,:,g]),obs[:,:,g],side="right")
                bad.append((1+rank)/(len(cal)+1)<=.05)
            bad = np.stack(bad,axis=-1)
            for hold in range(2,len(group)):
                others = [j for j in range(2,len(group)) if j!=hold]
                assert hold not in others
                for t in (0,1,hold):
                    # No held-out template is allowed in an alternative.
                    # The self-test only checks the generating model.
                    q,halo = obs[t,:,0],obs[t,:,1]
                    fire = logsumexp(obs[t][:,others],axis=1)-np.log(len(others))
                    combined = np.logaddexp(fire,halo)-np.log(2.)
                    failed = bad[t,:,0] & bad[t,:,1]
                    none = failed & bad[t][:,others].all(axis=1)
                    prior_win = q-halo>=np.log(10.)
                    after_win = q-combined>=np.log(10.)
                    assert np.all(none<=failed)
                    rates.append(dict(prior=prior,sample=sample,held=truths[group[hold]],
                        feature=feature,truth=truths[group[t]],n=len(test),
                        fail_Q_NFW=failed.mean(),fail_all=none.mean(),rescued=(failed&~none).mean(),
                        reject_self=bad[t,:,t].mean(),strong_Q_NFW=prior_win.mean(),
                        strong_Q_mix=after_win.mean(),strong_mix_Q=(combined-q>=np.log(10.)).mean(),
                        strong_Q_accepted=(after_win&~bad[t,:,0]).mean(),
                        strong_mix_but_all_fail=((combined-q>=np.log(10.))&none).mean(),
                        median_log_Q_mix=np.median(q-combined)))
assert len(checks)==6 and len(rates)>0
write("limits",limits)
write("rates",rates)
write("replay",checks)
np.savez_compressed("scores.npz",truths=truths,**storage)
if contrast:
    contrast.save(write)
print("HALO_TRANSFER_VERIFIED")
