"""Apply two reference distributions to identical held-out WALLABY signals."""
import csv
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, ".")
import forecast as fc
from mixture import evidence, signals
from shape import controls, write

TRUTHS = ("Q", "NFW", "m11q")
SETS = ("frozen", "local")


def draw(rows):
    fig, panels = plt.subplots(1, 2, figsize=(7.2,3.15), sharex=True, sharey=True)
    for ax, rings in zip(panels, (3,2)):
        for i, model in enumerate(TRUTHS):
            group = [r for r in rows if r["truth"] == model and r["rings"] == rings]
            assert len(group) == 3
            for k, r in enumerate(group):
                y = i+(k-1)*.19
                v = [100*r[m+"_strong_Q"] for m in SETS]
                ax.plot(v,[y,y],color="0.65",lw=1.2,zorder=1)
                ax.scatter(v[0],y,marker="o",s=36,edgecolor="#17689a",facecolor="none",zorder=3,
                           label="Original" if k==0 and i==0 else None)
                ax.scatter(v[1],y,marker="x",s=26,color="#b64724",zorder=4,
                           label="Mass matched" if k==0 and i==0 else None)
        ax.set_yticks(range(3),["QUMOND","NFW","m11q"])
        ax.set_ylim(2.95,-.94)
        ax.set_xlim(-4,104)
        ax.set_xticks([0,20,40,60,80,100])
        ax.tick_params(axis="both",direction="in")
        ax.text(.5,.93,"Three annuli" if rings==3 else "Outer two annuli",
                ha="center",va="center",transform=ax.transAxes)
        ax.legend(loc="lower center",frameon=False,ncol=2,handletextpad=.2,columnspacing=.6)
        ax.grid(axis="x", alpha=.18)
    panels[0].set_ylabel("Input model")
    fig.subplots_adjust(left=.15,right=.985,top=.97,bottom=.21,wspace=0)
    fig.supxlabel("Trials favouring QUMOND over NFW by at least ten to one (%)",x=.565,y=.035,fontsize=10)
    fig.savefig("paired.pdf")
    fig.savefig("paired.png",dpi=150)


def main():
    prior = fc.PRIORS[0]
    z = np.load("observed.npz",allow_pickle=False)
    common, orig = signals(z)
    covs, windows = controls(z)
    src, stars, gas, field, response, _, _ = fc.setup()
    donors = fc.halo_inputs()
    draws = np.load("draws.npz", allow_pickle=False)
    order = json.loads(Path("contract.json").read_text())["candidate_order"]
    tag = f"candidate{order.index(fc.NAME)}_{prior}_"
    rng = np.random.default_rng(fc.SEED)
    sigma = rng.choice(fc.ins.SIGMAS,4096)
    delta = rng.normal(0.,5.,4096)
    series, support = fc.forecasts(src,stars,gas,field,response,
           {"m11q":donors["m11q"]},draws,tag,prior,sigma,delta)
    pred = {("Q" if k=="QUMOND" else k):vals[0] for (k,p),vals in series.items() if p}
    for k,p in zip(("Q","NFW"),orig[:2],strict=True):
        np.testing.assert_allclose(pred[k][common],p,rtol=0,atol=1.e-9)
    split = json.loads(Path("split.json").read_text())
    tests = {k:np.array(split[prior+"_"+k]["test"]) for k in SETS}
    refs = {k:np.array(split[prior+"_"+k]["ref"]) for k in SETS}
    test = np.intersect1d(*tests.values())
    assert len(test)>0 and support["m11q"][test].all()
    for r in refs.values():
        assert not np.intersect1d(test,r).size
    with open("scores.csv") as f:
        old = list(csv.DictReader(f))
    distance = draws[tag+"distance_mpc"]
    info = dict(n=len(test),indices=test.tolist(),overlap_common=int(np.isin(test,common).sum()),
                distance_mpc={k:np.percentile(distance[idx],[16,50,84]).tolist()
                              for k,idx in dict(**refs, test=test).items()})
    rows = []
    # Reuse the full original noise and sign sequence. Restrict only after
    # reproducing the frozen rates, keeping the same mock in both evaluations.
    rng = np.random.default_rng(20261223)
    ix = tests["frozen"]
    subset = np.isin(ix,test)
    np.testing.assert_array_equal(np.sort(ix[subset]),test)
    sign = rng.choice([-1.,1.], (len(ix),1))
    for name, w in windows.items():
        errors = w[rng.permutation(np.arange(len(ix))%len(w))]
        for start in (0,1):
            c = np.mean([a for t,a in covs.items() if t != name],axis=0)
            L = np.linalg.cholesky(c[start:,start:])
            def white(x):
                return np.linalg.solve(L,x[:,start:].T).T
            for truth in TRUTHS:
                mock = white(pred[truth][ix]*sign + errors)
                entry = dict(field=name,rings=3-start,truth=truth,n=len(test))
                margins = {}
                for key, ref in refs.items():
                    use = mock if key=="frozen" else mock[subset]
                    ll = [evidence(white(pred[m][ref]),use) for m in ("Q","NFW")]
                    b = ll[0]-ll[1]
                    assert np.isfinite(b).all()
                    if key=="frozen":
                        r, = [r for r in old if r["subset"]==key and r["prior"]==prior and
                              r["truth"]==truth and r["field"]==name and int(r["rings"])==3-start and
                              r["alternative"]=="NFW"]
                        for k, val in (("Q",b>0),("strong_Q",b>=np.log(10.)),("strong_halo",b<=-np.log(10.))):
                            assert float(r[k]) == val.mean()
                        b = b[subset]
                    margins[key] = b
                    entry.update({key+"_strong_Q":(b>=np.log(10.)).mean(),
                                  key+"_strong_NFW":(b<=-np.log(10.)).mean(),
                                  key+"_Q":(b>0).mean()})
                a,b = [margins[k] for k in SETS]
                entry.update(new_Q=((a<np.log(10.))&(b>=np.log(10.))).mean(),
                             lost_Q=((a>=np.log(10.))&(b<np.log(10.))).mean(),
                             median_log_change=np.median(b-a))
                np.testing.assert_allclose(entry["local_strong_Q"]-entry["frozen_strong_Q"],
                                           entry["new_Q"]-entry["lost_Q"],atol=1.e-12)
                rows.append(entry)
    info["means"] = {}
    for model in TRUTHS:
        for count in (3,2):
            use = [r for r in rows if r["truth"]==model and r["rings"]==count]
            assert len(use)==3
            info["means"][model+str(count)] = {k: np.mean([r[k] for r in use]) for k in
                ("frozen_strong_Q","local_strong_Q","frozen_strong_NFW","local_strong_NFW","new_Q","lost_Q")}
    write("paired.csv",rows)
    Path("paired.json").write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")
    draw(rows)


if __name__=="__main__":
    main()
