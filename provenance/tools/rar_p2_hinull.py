"""Project out line-profile changes learned from weak perturbations in training draws."""
import csv
import sys
import numpy as np
from scipy.special import logsumexp

sys.path.insert(0,".")
from stress import N, PRIORS, density


def write(name, rows):
    with open(name+".csv","x",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def fraction(x, projection):
    return np.sum((x@projection)**2)/np.sum(x**2)


def score(x):
    return logsumexp(x[:,:,0],axis=-1)-logsumexp(x[:,:,1],axis=-1)


bank = np.load("bank.npz",allow_pickle=False)
sky = np.load("screened.npz",allow_pickle=False)
ring = np.load("conditional.npz",allow_pickle=False)
free = np.load("mixtures.npz",allow_pickle=False)
old = np.load("original.npz",allow_pickle=False)
prev = np.load("held.npz",allow_pickle=False)["lp"]
with open("sites.csv") as f:
    names = {int(x["index"]):x["name"] for x in csv.DictReader(f)}
with open("held.csv") as f:
    oldrates = list(csv.DictReader(f))
geometry, rows, basis = [], [], {}
# field, prior, method, scenario, true structure, fit structure, true gravity, survey, fit gravity
scenarios = ("random","zero_cal","four_cal","zero","one","eight")
methods = ("original","first","energy95")
lp = np.full((6,2,3,len(scenarios),2,2,2,N//2,2),np.nan)
for i in range(1,7):
    print(i,names[i],flush=True)
    C = bank[f"{i}_autocorrelation_hanning"]
    dim = len(C)
    inv = np.linalg.inv(np.linalg.cholesky(C))
    rng = np.random.default_rng(874162+i)
    sign = rng.choice([-1.,1.],size=(N,1))
    noise = rng.normal(size=(N,dim))
    rng.normal(size=(N//2,1))  # Gaussian flux coefficient in the original survey
    endpoint = rng.integers(2,size=(N//2,1))
    def whiten(x):
        return x.reshape(2,2,2*N,dim)@inv.T
    # The basis is common to both stellar priors, both gravity labels and both
    # kinds of curve. Random sign symmetry gives a zero population mean.
    train, raw, trials = [], set(), set()
    for prior in PRIORS:
        key = f"{i}_{prior}"
        ids = bank[key+"_indices"]
        assert np.unique(ids).size == 2*N
        raw.update(ids[:N])
        trials.update(ids[N:])
        train.append(whiten(free[key+"_1"]-sky[key])[:,:,:N].reshape(-1,dim))
    assert not raw.intersection(trials)
    train = np.vstack(train)
    vals,V = np.linalg.eigh(train.T@train)
    vals,V = vals[::-1],V[:,::-1]
    cumulative = np.cumsum(vals)/vals.sum()
    k = 1+int(np.searchsorted(cumulative,.95))
    assert 1 <= k < dim
    basis[str(i)] = V
    for p,prior in enumerate(PRIORS):
        key = f"{i}_{prior}"
        zero = whiten(sky[key])
        four = whiten(ring[key][1])
        one = whiten(free[key+"_1"])
        eight = whiten(free[key+"_8"])
        a,b = zero[:,:,N:N+N//2],four[:,:,N:N+N//2]
        signals = np.concatenate([np.where(endpoint,b,a),a,b]+[
            u[:,:,-N//2:] for u in (zero,one,eight)],axis=2)
        e = np.r_[np.tile(np.arange(N//2),3),np.tile(np.arange(N//2,N),3)]
        obs = signals*sign[e]+noise[e]
        oldset = np.concatenate((prev[i,p,2,:1],old["ends"][i,p],prev[i,p,2,1:]),axis=0)
        lp[i-1,p,0] = oldset
        for m,rank in enumerate((1,k),1):
            P = V[:,rank:]
            R = inv.T@P
            np.testing.assert_allclose(R.T@C@R,np.eye(dim-rank),atol=1.e-9)
            np.testing.assert_allclose(fraction(train,P),1.-cumulative[rank-1],atol=1.e-10)
            for g,label in enumerate(("Q","NFW")):
                signal = zero[0,g,-N//2:]-zero[1,g,-N//2:]
                contamination = (eight-zero)[:,g,-N//2:]
                geometry.append(dict(index=i,name=names[i],prior=prior,gravity=label,
                           method=methods[m],dimensions=dim,removed=rank,
                           fraction_training=fraction(train,P),fraction_eight=fraction(contamination,P),
                           fraction_structure=fraction(signal,P)))
            if m==2 and k==1:
                lp[i-1,p,2]=lp[i-1,p,1]
                continue
            # Reproduce one unprojected pair in each galaxy to check random numbers,
            # both endpoint templates, and the held-out eight-update signals.
            for fit in (0,1):
                for s in (0,1):
                    for j in range(3):
                        y = obs[s,:,j*N:(j+1)*N]
                        for proj in ([np.eye(dim),P] if (p,m,fit,s,j)==(0,1,1,1,2) else [P]):
                            x,y0,y1 = y@proj,zero[fit,:,:N]@proj,four[fit,:,:N]@proj
                            ll = np.logaddexp(density(x,y0),density(x,y1))-np.log(2.)
                            values = ll.reshape(2,2,N//2,2).swapaxes(0,1)
                            if proj.shape[1]==dim:
                                np.testing.assert_allclose(values,oldset[4:,s,fit],atol=1.e-8,rtol=0)
                            else:
                                lp[i-1,p,m,2*j:2*j+2,s,fit] = values
assert np.isfinite(lp).all()
for sample,ids in (("primary",[0,1,2,3,4,5]),("no_pilot",[0,1,2,4,5]),
                   ("no_J130235",[0,1,2,3,4]),("centrals",[2,3])):
    for p,prior in enumerate(PRIORS):
        for m,method in enumerate(methods):
            joint = lp[ids,p,m].sum(axis=0)
            delta = score(joint)
            cut = np.sort(delta[:3,1],axis=-1)[:,:,487].max()
            assert ((delta[:3,1]>cut).mean(axis=-1)<=.05).all()
            for t,iteration in enumerate((0,1,8),3):
                power,false = (delta[t]>cut).mean(axis=-1)
                phys = joint[t,0,0]
                reject = np.ones((2,N//2),bool)
                for g in (0,1):
                    base = np.sort(joint[0,0,0,g,:,g])
                    rank = np.searchsorted(base,phys[:,:,g],side="right")
                    reject &= (1+rank)/(1+len(base)) <= .05
                correct = (phys[:,:,0]-phys[:,:,1])*np.array([1.,-1.])[:,None] > 0
                row = dict(sample=sample,prior=prior,method=method,iterations=iteration,
                           cut=cut,power=power.mean(),false=false.mean(),power_Q=power[0],
                           power_N=power[1],false_Q=false[0],false_N=false[1],
                           reject_both=reject.mean(),gravity_accuracy=correct.mean())
                if m==0:
                    ref, = [r for r in oldrates if r["sample"]==sample and r["prior"]==prior and
                            r["method"]=="mixture" and int(r["iterations"])==iteration]
                    for col,oldcol in [("cut","limit"),("power","guard_power"),("false","guard_false"),
                                       ("false_Q","guard_Q"),("false_N","guard_N"),("reject_both","reject_both")]:
                        np.testing.assert_allclose(row[col],float(ref[oldcol]),rtol=0,atol=1.e-9)
                rows.append(row)
write("geometry",geometry)
write("rates",rows)
np.savez_compressed("projected.npz",lp=lp,**basis)
print("HI_PROJECTION_VERIFIED")
