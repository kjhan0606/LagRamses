"""Measure the time term without fitting a coefficient to the force residual."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def save(name,rows):
    with open(name+".csv","x",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def key(t):
    return t["tracer"],float(t["width"]),float(t["height"]),float(t["r"])


def arr(rows,k):
    return np.array([float(t[k]) for t in rows])


def rms(y):
    return np.sqrt(y@y/len(y))


mom = read("moments")
lookup = {(int(t["j"]),key(t)):t for t in mom}
expected = {(j,(t,b,H,r)) for j in (600,599,598) for t in ("all","neutral_proxy")
            for b in (1.,1.5,2.) for H in (3.,6.,10.) for r in np.arange(7.25,10.,.5)}
assert set(lookup)==expected and len(lookup)==len(mom)
balance = read("budget")
result,summary = [],[]
for row in balance:
    track = [lookup[j,key(row)] for j in (600,599,598)]
    current = track[0]
    for k,z in (("mass","mass"),("vr","vr"),("vp","vphi")):
        np.testing.assert_allclose(float(current[k]),float(row[z]),rtol=1.e-11,atol=1.e-9)
    x = arr(track,"t")
    assert x[2]<x[1]<x[0]==0.
    coefs = np.linalg.solve(np.stack([np.ones(3),x,x**2]),[0.,1.,0.])
    np.testing.assert_allclose(coefs@(3+4*x-27*x**2),4.,rtol=0.,atol=2.e-11)
    y = arr(track,"moment")/float(current["mass"])
    # Differentiate the integrated momentum. Do not differentiate the ratio.
    terms = dict(short=-(y[1]-y[0])/x[1],wide=-(y[2]-y[0])/x[2],quad=-coefs@y)
    base = float(row["unclosed"])
    result.append(dict(**row,**terms,**{"after_"+k:base-v for k,v in terms.items()},
                       weight_rate=(coefs@arr(track,"mass"))/float(current["mass"])))
save("evolution",result)
for n in (512,384,256):
    for tracer in ("all","neutral_proxy"):
        for b in (1.,1.5,2.):
            for H in (3.,6.,10.):
                t = [z for z in result if int(z["n"])==n and key(z)[:3]==(tracer,b,H)]
                np.testing.assert_array_equal(arr(t,"r"),np.arange(7.25,10.,.5))
                e = arr(t,"unclosed")
                row = dict(n=n,tracer=tracer,width=b,height=H,initial=rms(e),force=rms(arr(t,"force")))
                for k in ("short","wide","quad"):
                    row[k] = rms(arr(t,"after_"+k))
                    row[k+"_fraction"] = row[k]/row["initial"]
                summary.append(row)
                if (n,tracer,b,H)==(512,"all",1.5,6.):
                    selected = t
save("rms",summary)
for tracer in ("all","neutral_proxy"):
    for k in ("short","wide","quad"):
        y = [t[k+"_fraction"] for t in summary if t["tracer"]==tracer]
        print(tracer,k,min(y),max(y))

plt.rcParams.update({"font.size":10,"legend.fontsize":10,"xtick.direction":"in",
                     "ytick.direction":"in","pdf.fonttype":42})
fig,(a,b) = plt.subplots(1,2,figsize=(8.4,4.45),sharey=True,gridspec_kw={"wspace":0})
r = arr(selected,"r")
color = {"short":"#0072b2","wide":"#008565","quad":"#bf4200"}
for panel,title in ((a,"Time dependence of radial momentum"),(b,"Residual after the time derivative")):
    panel.text(.04,.93,title,transform=panel.transAxes,weight="bold")
    panel.axhline(0,color="0.7",lw=.7)
    panel.set_xlim(7.1,9.9)
    panel.set_xticks([7.5,8.,8.5,9.,9.5])
    panel.set_xlabel(r"$R$ (kpc)")
    panel.tick_params(top=True,right=True)
    panel.plot(r,arr(selected,"unclosed")/1000,"o-",ms=4,color="#212121",label="Original residual")
    for k,name,ls in (("short","2.29 Myr","s--"),("wide","4.58 Myr","^:"),("quad","Quadratic","D-.")):
        y = arr(selected,k if panel==a else "after_"+k)
        panel.plot(r,y/1000,ls,color=color[k],ms=4,label=name)
    panel.legend(loc="upper left",bbox_to_anchor=(.01,.905),frameon=False,ncol=2,
                 handlelength=1.6,handletextpad=.5,columnspacing=.9)
low,high = a.get_ylim()
a.set_ylim(low,high+.46*(high-low))
a.set_ylabel(r"$10^3$ km$^2$ s$^{-2}$")
fig.subplots_adjust(left=.097,right=.98,top=.97,bottom=.133)
fig.savefig("history.pdf")
fig.savefig("history.png",dpi=130)
print("FIRE_TIME_TERM_VERIFIED")
