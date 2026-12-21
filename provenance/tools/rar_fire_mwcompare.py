"""Fixed radial contrasts in the native and QUMOND fields of each galaxy."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt

SI = 1.e6/3.0856775814913673e19
r = np.arange(.75,18.,.5)
outer = (r>=7.25)&(r<=9.75)
window = (r>=3.25)&(r<=15.75)
assert outer.sum()==6
models = ("bar","native","Q")
hosts = Path("names.txt").read_text().split()


def write(name,rows):
    with open(name+".csv","x",newline="") as f:
        out = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def contrast(y,step):
    # Exclude missing and non-positive entries, including any missing neighbour.
    k = int(round(step/.5))
    z = np.where(y>0,np.log10(np.maximum(y,1.e-100)),np.nan)
    w = np.log(r[k:-k]/r[:-2*k])/np.log(r[2*k:]/r[:-2*k])
    out = np.full_like(z,np.nan)
    out[k:-k] = z[k:-k]-(1-w)*z[:-2*k]-w*z[2*k:]
    return out


for step in (1.,2.):
    np.testing.assert_allclose(contrast(r**-1.7,step)[window],0.,atol=2.e-14)
    test = r**2
    test[15] *= 10**.01
    np.testing.assert_allclose(contrast(test,step)[15],.01,atol=1.e-13)

curves,features,summary = [],[],[]
base,selection = {},{}
for h in hosts:
    with open(h+".csv") as f:
        raw = list(csv.DictReader(f))
    fields = {}
    for n,cut in ((512,20),(256,20),(384,20),(384,30)):
        rows = [t for t in raw if int(t["n"])==n and int(t["cut"])==cut]
        if cut==30 and not rows:
            continue
        assert len(rows)==len(r) and all(t["host"]==h for t in rows)
        np.testing.assert_array_equal(r,[float(t["r"]) for t in rows])
        fields[n,cut] = a = {k:np.array([float(t[k]) for t in rows]) for k in rows[0] if k!="host"}
        assert min(a["Q"])>0 and min(a["native"])>0
        valid = (a["vphi"]>0)&(a["neff"]>=100)
        a["gas"] = np.where(valid,a["rot"],np.nan)
        for k in (*models,"gas"):
            a["V"+k] = np.sqrt(np.maximum(0,a[k])*r/SI)
        a["diff"] = np.log10(a["native"]/a["Q"])
        a["dv"] = a["Vnative"]-a["VQ"]
        for k in (*models,"gas"):
            a["C"+k] = contrast(a[k],1.)
    ref = base[h] = fields[512,20]
    ids = np.flatnonzero(window&np.isfinite(ref["Cbar"]))
    assert len(ids)>0
    i = selection[h] = ids[np.argmax(abs(ref["Cbar"][ids]))]
    j = np.flatnonzero(window)[np.argmax(abs(ref["dv"][window]))]
    for (n,cut),t in fields.items():
        tag = dict(host=h,n=n,cut=cut)
        for k in ("vphi","neff","rot"):
            np.testing.assert_array_equal(t[k],ref[k])
        spread = np.maximum.reduce([abs(t[k]/ref[k]-1) for k in models])
        quad = max(max(abs(t[k+"_quad"]/t[k])) for k in models) if "Q_quad" in t else None
        for p in range(len(r)):
            curves.append(dict(**tag,r=r[p],relative_change=spread[p],
                               **{k:t[k][p] for k in (*models,"gas","Vbar","Vnative","VQ","Vgas",
                                                      "neff","diff","dv","Cbar","Cnative","CQ","Cgas")}))
        summary.append(dict(**tag,mean_dex=np.mean(t["diff"][outer]),mean_kms=np.mean(t["dv"][outer]),
                            positive=int(np.sum(t["dv"][outer]>0)),outer_change=max(spread[outer]),
                            peak_r=r[j],peak_dv=t["dv"][j],peak_change=spread[j],
                            max_change=max(spread[window]),quad=quad,valid_gas=int(np.isfinite(t["gas"][outer]).sum())))
        for step in (1,2):
            pos = [i-2*step,i,i+2*step]
            cs = {k:contrast(t[k],step)[i] for k in (*models,"gas")}
            # At fixed radius the change in log acceleration from curvature
            # equals twice the corresponding change in log circular speed.
            for k in (*models,"gas"):
                if np.isfinite(cs[k]):
                    np.testing.assert_allclose(cs[k],2*contrast(t["V"+k],step)[i],atol=1.e-12)
            features.append(dict(**tag,step=step,r=r[i],**cs,gap=cs["native"]-cs["Q"],
                                 gas_bias=cs["gas"]-cs["native"],force_change=max(spread[pos]),
                                 min_neff=min(t["neff"][pos]),stream_ok=int(np.isfinite(cs["gas"]))))
    print(h,"fixed radius",r[i],flush=True)
write("curves",curves)
write("features",features)
write("summary",summary)

plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
cols = 3 if len(hosts)==3 else 4
blocks = len(hosts)//cols
assert blocks*cols==len(hosts)
fig,axes = plt.subplots(3*blocks,cols,figsize=(3.55*cols,7.*blocks),squeeze=False,
                       gridspec_kw={"wspace":0,"hspace":0})
colors = dict(bar="#5d6471",native="#006598",Q="#be4113",gas="#228452")
for k,h in enumerate(hosts):
    col = k%cols
    top,mid,low = axes[(k//cols)*3:(k//cols)*3+3,col]
    ref = base[h]
    for ax in (top,mid,low):
        ax.set_xlim(.35,18.1)
        ax.set_xticks([3,6,9,12,15])
        ax.tick_params(top=True,right=True,labelbottom=ax is low and k//cols==blocks-1)
        ax.axvspan(7.25,9.75,color="#e6edf3",alpha=.8,lw=0)
        ax.axvline(r[selection[h]],color=".45",ls=":",lw=1.)
    for v,label in (("bar","Baryons"),("native","Native"),("Q","QUMOND"),("gas","Gas")):
        style = dict(color=colors[v],lw=1.4) if v!="gas" else dict(color=colors[v],ls="none",marker=".",ms=4)
        top.plot(r,ref["V"+v],label=label,**style)
        low.plot(r[window],ref["C"+v][window]*1000,**style)
    top.text(.04,.94,h,va="top",transform=top.transAxes,fontweight="bold")
    if col==0:
        top.legend(loc="upper right",frameon=False,ncol=2,columnspacing=.7,handlelength=1.3,handletextpad=.3)
        top.set_ylabel("Speed (km/s)")
        mid.set_ylabel("$\\log_{10}(g_{\\mathrm{N+DM}}/g_{\\mathrm{Q}})$")
        low.set_ylabel("Contrast (0.001 dex)")
    mid.plot(r,ref["diff"],color="#383d56",lw=1.5)
    for ax in (mid,low):
        ax.axhline(0,color=".6",lw=.65,zorder=0)
    if k//cols==blocks-1:
        low.set_xlabel("Radius (kpc)")
for j,line in enumerate(axes):
    lo = min(ax.get_ylim()[0] for ax in line)
    hi = max(ax.get_ylim()[1] for ax in line)
    if j%3==0:
        lo,hi = 0,hi*1.48
    for col,ax in enumerate(line):
        ax.set_ylim(lo,hi)
        ax.yaxis.set_major_locator(plt.MaxNLocator(5,prune="both"))
        ax.tick_params(labelleft=col==0)
fig.subplots_adjust(left=.09,bottom=.075/blocks,right=.99,top=.99)
for ext in ("pdf","png"):
    fig.savefig("curves."+ext,dpi=135)
print("MW_COMPARISON_VERIFIED")
