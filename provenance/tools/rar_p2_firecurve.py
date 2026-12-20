"""Plot circular-speed differences and average over stellar profiles before comparing gravity."""
import sys
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0,".")
from predict import predict,write

def read(name):
    with open(name+".csv") as src:
        return list(csv.DictReader(src))

data = np.load("prediction.npz",allow_pickle=False)
reference = np.load("components.npz",allow_pickle=False)
C,ids = reference["C"],reference["ids"]
train,test = ids<1024,ids>=1536
L = np.linalg.cholesky(C)
inv = np.linalg.inv(L)
noise,sign = [],[]
for seed in range(912001,912017):
    rng = np.random.default_rng(seed)
    noise.append((rng.normal(size=(2048,21))@L.T)[ids[test]])
    sign.append(rng.choice([-1.,1.],(2048,1))[ids[test]])
noise,sign = np.stack(noise),np.stack(sign)
rates = read("rates")
sources = ["fine_constant","fine_grid","fine_area"]
out = []

for source in sources:
    y = (data[source][[0,3]][:,test][:,None]*sign+noise)@inv.T
    logs = []
    for label in sources[:2]:
        lib = data[label][:,train]@inv.T
        logs.append(np.array([predict(m,y) for m in lib]))
    logs.append(np.logaddexp(*logs)-np.log(2.))
    for (q,n,i,e),fit in zip(logs,sources[:2]+["average"]):
        for weight in (0.,.25):
            alt = np.logaddexp(n+np.log(.5),i+np.log(.5-weight))
            if weight>0:
                alt = np.logaddexp(alt,e+np.log(weight))
            power,false = (q-alt>=np.log(10.)).mean(axis=2)
            if fit!="average" and source!="fine_area":
                old, = [r for r in rates if r["injection"]==source and
                        r["fit"]==fit and float(r["weight"])==weight]
                np.testing.assert_allclose([power.mean(),false.mean()],[float(old["power"]),float(old["false_Q"])])
            out.append(dict(source=source,fit=fit,weight=weight,power=power.mean(),false_Q=false.mean(),
                            min_false=false.min(),max_false=false.max()))
write("summary",out)

profiles = read("profiles")
plt.rcParams.update({"font.size":11, "pdf.fonttype":42, "axes.linewidth":.85})
fig,axs = plt.subplots(1,2,sharey=True,figsize=(8.5,3.95))
fig.subplots_adjust(left=.111,bottom=.185,top=.98,right=.99,wspace=0)
for ax,label,title in zip(axs,sources,["Constant within annuli","Continuous stellar profile"]):
    rows = [r for r in profiles if r["tag"]==label]
    col = lambda name: np.array([float(r[name]) for r in rows])
    x = col("beams")
    np.testing.assert_allclose(x,np.arange(1,25)/8.)
    ax.axhline(0,color=".52",lw=.8)
    for name,color,ls in [("QUMOND","#1658a5","-"),("NFW","#ad520e","--"),("m11i","#00816c","-.")]:
        key = name+"_minus_e"
        ax.plot(x,col(key+"50"),ls,color=color,label=name,lw=2)
        if name=="QUMOND":
            ax.fill_between(x,col(key+"16"),col(key+"84"),color=color,alpha=.22,lw=0)
    ax.set(xlim=(0,3.05),ylim=(-24,26),xticks=[.5,1,1.5,2,2.5,3],xlabel=r"$R\,/\,{\rm FWHM}_{\rm beam}$")
    ax.text(.04,.95,title,va="top",transform=ax.transAxes)
    ax.tick_params(which="both",direction="in",top=True,right=True)
axs[1].legend(loc="upper right",bbox_to_anchor=(1,.86),frameon=False,borderpad=0,labelspacing=.28)
axs[0].set_ylabel(r"$V_{\rm c}-V_{\rm c,\,m11e}$ (km s$^{-1}$)")
for ext in ["png","pdf"]:
    fig.savefig("comparison."+ext,dpi=165)
print("PROFILE_SENSITIVITY_VERIFIED")
