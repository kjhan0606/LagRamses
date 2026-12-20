"""Evaluate NGC 5105 on continuously drawn orientations with independent tilt constraints."""
from csv import DictReader
from itertools import product
from pathlib import Path
import json
import numpy as np
from scipy.special import logsumexp

from synth import (angles, curves, disc, maps, phase, q0, spatial, whiten, write, x, y)

models = ["Q", "m12r_res7100", "m12z_res4200"]
parameters = list(product(models, [r["case"] for r in disc], maps))
assert len(parameters)==162
N = 4096
rng = np.random.default_rng(51051799065)


def projection(left, right):
    # The fixed-point derivative is bounded by 0.1*68/(28*0.65).
    ring = phase.copy()
    for _ in range(28):
        q = q0 + left + (right-left)*np.clip((ring-40.)/28.,0.,1.)
        ring = np.sqrt(x*x + (y/q)**2)
    if np.max(np.abs(q-q0-left-(right-left)*np.clip((ring-40.)/28.,0.,1.))) > 2.e-10:
        raise ValueError("Tilt inversion did not converge")
    return ring, np.sqrt(1-q*q)*x/np.maximum(ring,1.e-12)


def signal(index, sky):
    model, key, sigma = parameters[index]
    ring, proj = sky
    los = proj*np.interp(ring, np.r_[0.,angles], np.r_[0.,curves[key,model]])
    position = los*10 + 2600
    lo = position.astype(int)
    if lo.min()<0 or lo.max()+1>=len(maps[sigma]):
        raise ValueError("Spectral grid exceeded")
    frac = (position-lo)[:,None]
    # Matrix products on both endpoints avoid forming a third sky-by-channel array.
    image = (spatial*(1.-frac.T))@maps[sigma][lo] + (spatial*frac.T)@maps[sigma][lo+1]
    return whiten(image).ravel()


old = np.load("templates.npz", allow_pickle=False)["X"]
with open("labels.csv") as stream:
    labels = list(DictReader(stream))
for label in labels:
    i = parameters.index((label["model"],label["case"],float(label["sigma"])))
    value = signal(i, projection(float(label["left"]),float(label["right"])))
    np.testing.assert_allclose(value,old[int(label["id"])],atol=1.e-9,rtol=0.)
with open("rates.csv") as stream:
    archived = {r["fit"]:float(r["threshold"]) for r in DictReader(stream) if
                r["sample"]=="all" and r["halo"]=="both" and r["generated"]=="both" and r["truth"]==r["fit"]}
print("1458 SPECTRA VERIFIED",flush=True)
# Each calibration and test sample draws its own continuous orientations.
# The early block of each class calibrates the null, the second evaluates power and size.
n = 4*N
halo = np.tile(np.repeat([False,True],N),2)
idx = rng.integers(0,54,n)+54*halo*rng.integers(1,3,n)
shifts = rng.uniform(-.05,.05,(n,2))
incl = np.rad2deg(np.arccos(q0+shifts))
noise_i = rng.standard_normal((n,2))
origin = old.mean(0)
Z = rng.standard_normal((n,old.shape[1]))
for j in range(n):
    Z[j] += signal(idx[j],projection(*shifts[j]))-origin
    if (j+1)%4096==0:
        print("Mock spectra",j+1,flush=True)

rows = []
def report(name, order, score, cut=None):
    assert score.shape==(n,) and np.isfinite(score).all()
    if cut is None:
        cut = np.sort(score[N:2*N])[int(np.ceil(.95*(1+N)))-1]
    for gen, use in [("Q", slice(2*N,3*N)),("both",slice(3*N,4*N))]:
        count = int(np.count_nonzero(score[use]>cut))
        rows.append(dict(method=name,order=order,generated=gen,threshold=cut,count=count,n=N,rate=count/N))
    print(name,order,rows[-2]["rate"],rows[-1]["rate"],flush=True)


def evidence(z, bank):
    b = bank-origin
    return z@b.T-.5*np.sum(b*b,axis=1)


def score_delta(ll):
    return ll[:,0]-np.logaddexp(ll[:,1],ll[:,2])+np.log(2.)


for grid in ("fixed","varying"):
    def keep(row):
        return grid=="varying" or float(row["left"])==float(row["right"])==0.
    means = [old[[j for j, row in enumerate(labels) if row["model"]==m and keep(row)]] for m in models]
    assert len({len(v) for v in means})==1
    ratios = score_delta(np.column_stack([logsumexp(evidence(Z, bank),axis=1) for bank in means]))
    report("original_"+grid,0,ratios,archived[grid])

scores = {}
for order in (5,9):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    points = np.array(list(product(.05*nodes,repeat=2)))
    logw = np.log(np.outer(weights,weights).ravel()/4.)
    np.testing.assert_allclose(logsumexp(logw),0.,atol=1.e-12)
    tilt = np.rad2deg(np.arccos(q0+points))
    # Sum over the three dispersions and 18 discs inside each orientation.
    bank = np.empty((order**2,162,816))
    for k, pt in enumerate(points):
        sky = projection(*pt)
        for i in range(162):
            bank[k,i] = signal(i,sky)
    loglike = np.empty((n,3,len(points)))
    for m in range(3):
        b = bank[:,m*54:(m+1)*54,:].reshape(-1,816)
        for a in range(0,n,256):
            raw = evidence(Z[a:a+256],b).reshape(-1,len(points),54)
            loglike[a:a+256,m,:] = logsumexp(raw,axis=2)-np.log(54)
    del bank, b
    for unc in (None,4.,2.,1.):
        key = "uniform" if unc is None else "sigma_"+str(int(unc))
        weight = logw
        if unc:
            observed = incl+unc*noise_i
            weight = logw-.5*np.sum(((tilt[None,:,:]-observed[:,None,:])/unc)**2,axis=2)
            weight = weight[:,None,:]
        score = score_delta(logsumexp(loglike+weight,axis=2))
        report(key,order,score)
        scores[key,order] = score
write("sensitivity",rows)
summary = {"seed":51051799065,"N":N,"q0":q0,"inclinations":np.rad2deg(np.arccos(q0+np.array([-.05,0.,.05]))).tolist()}
for key in ("uniform","sigma_4","sigma_2","sigma_1"):
    delta = scores[key,5]-scores[key,9]
    summary[key] = dict(median_abs=float(np.median(abs(delta))),p95_abs=float(np.quantile(abs(delta),.95)),
                        max_abs=float(abs(delta).max()))
Path("report.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("M12_TILT_VERIFIED")
