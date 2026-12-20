"""Compare paired spectral statistics at matched nuisance values."""
import csv
from itertools import product

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import ndtr

with open("comparison.csv") as f:
    rows = list(csv.DictReader(f))
samples = np.load("sample.npz",allow_pickle=False)
names = list(dict.fromkeys(r["name"] for r in rows))
assert len(names)==7 and len(rows)==336
series = []
models = list(product(("constant_sfr_broad","broad_formed_mass"),
                      ("beam_independent_channels","autocorrelation_hanning")))
cases = [("first",0,"affine"),("spectral",0,"affine"),("spectral",1,"affine"),
         ("spectral",0,"quadratic"),("spectral",1,"quadratic")]
for prior,noise in models:
    values = []
    for method,offset,removed in cases:
        ds = []
        for i,name in enumerate(names):
            r, = [r for r in rows if tuple(r[k] for k in
                  ("name","prior","noise","method","offset","removed"))
                  ==(name,prior,noise,method,str(offset),removed)]
            tag = "first" if method=="first" else str(offset)
            d = samples[f"{i}_{prior}_{noise}_{tag}"][2 if removed=="affine" else 3]
            assert d.shape==(512,) and np.isfinite(d).all()
            np.testing.assert_allclose(ndtr(.5*d).mean(),float(r["accuracy"]))
            np.testing.assert_allclose(np.mean(d**2),float(r["mean_d2"]))
            ds.append(np.mean(d**2))
        total = sum(ds)
        top = int(np.argmax(ds))
        bound = ndtr(.5*np.sqrt(total))
        values.append(bound)
        series.append(dict(prior=prior,noise=noise,method=method,offset=offset,removed=removed,
                      rms_d=np.sqrt(total),upper=bound,largest=names[top],share=ds[top]/total,
                      without_largest=ndtr(.5*np.sqrt(total-ds[top]))))
    assert values[1]>=values[0] and values[1]>=max(values[2],values[3]) and min(values[2:4])>=values[4]
with open("joint.csv","w",newline="") as f:
    w=csv.DictWriter(f,list(series[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(series)
plt.rcParams.update({"font.size":10,"axes.linewidth":.7,"pdf.fonttype":42})
fig,ax=plt.subplots(figsize=(7.4,4.35))
fig.subplots_adjust(left=.34,right=.972,top=.975,bottom=.14)
for i,(prior,noise) in enumerate(models):
    y=np.arange(5)+(i-1.5)*.16
    color=["#005d89","#ae4800"][i//2]
    label=["Constant SFR","Formed mass"][i//2]+["  /  independent","  /  Hanning"][i%2]
    ax.plot([100*r["upper"] for r in series[5*i:5*i+5]],y,["o","s"][i%2],ms=5.5,
            mfc=["white",color][i%2],mec=color,label=label)
ax.set_yticks(range(5),["First moment, linear","Line shape, linear","Linear, omit inner annulus",
                        "Line shape, quadratic","Quadratic, omit inner annulus"])
ax.set_xlim(48,102)
ax.set_ylim(4.55,-2)
ax.set_xticks(range(50,101,10))
ax.grid(axis="x",color=".9",lw=.7)
ax.tick_params(direction="in",top=True,right=True)
ax.legend(loc="upper center",ncol=2,framealpha=1,edgecolor="none",columnspacing=.9,
          handletextpad=.2,handlelength=1.2)
ax.set_xlabel("Upper bound on accuracy for known model pairs (%)")
for fmt in ("pdf","png"):
    fig.savefig("seven."+fmt,dpi=160)
print("SEVEN_FIGURE_VERIFIED")
