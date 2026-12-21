"""Unscaled radial accelerations and their mean and radial contributions."""
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


def read(name):
    with open(name+".csv") as stream:
        return list(csv.DictReader(stream))


def write(name,rows):
    with open(name+".csv","x",newline="") as f:
        out = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def rms(x):
    return np.sqrt(np.mean(np.square(x)))


def empirical(g):
    return g/(-np.expm1(-np.sqrt(g/1.2e-10)))


groups = {}
for label in ("lower","larger"):
    if Path(label+".csv").exists():
        groups[label] = read(label)
assert groups
cases = ((512,20),(256,20),(384,20),(384,30))
pairs = (("native","Q"),("gas","native"),("gas","Q"),("native","ref"),("Q","ref"),("gas","ref"))
cells,units,stats = [],[],[]
display = {}
for label,rows in groups.items():
    hosts = sorted({t["host"] for t in rows})
    assert len(hosts)==(8 if label=="lower" else 3)
    means = {(t["host"],int(t["n"]),int(t["cut"])):float(t["mean_dex"])
             for t in read(label+"_summary")}
    for n,cut in cases:
        for h in hosts:
            sel = [t for t in rows if int(t["n"])==n and int(t["cut"])==cut and t["host"]==h]
            if not sel:
                assert cut==30
                continue
            tag = dict(group=label,host=h,n=n,cut=cut)
            a = {k:np.array([float(t[k]) for t in sel]) for k in ("bar","native","Q","gas","r","relative_change")}
            r = a["r"]
            np.testing.assert_array_equal(r,np.arange(.75,18.,.5))
            assert np.min(a["bar"][(r>=3.25)&(r<=15.75)])>0
            with np.errstate(invalid="ignore",divide="ignore"):
                a["ref"] = empirical(a["bar"])
            if n==512:
                display[h] = a
            for i in np.flatnonzero((r>=3.25)&(r<=15.75)):
                cells.append(dict(**tag,r=r[i],gbar=a["bar"][i],ref=a["ref"][i],
                                  **{k:np.log10(a[k][i]/a["ref"][i]) for k in ("native","Q","gas")}))
            for span,mask in (("outer",(r>=7.25)&(r<=9.75)),("wide",(r>=3.25)&(r<=15.75))):
                goodgas = np.isfinite(a["gas"][mask])
                bad = np.sum(a["relative_change"][mask]>.05)
                for first,other in pairs:
                    d = np.log10(a[first][mask]/a[other][mask])
                    if not np.isfinite(d).all():
                        assert first=="gas"
                        continue
                    m = np.mean(d)
                    if first=="native" and other=="Q" and span=="outer":
                        assert abs(m-means[h,n,cut])<1.e-12
                    units.append(dict(**tag,span=span,quantity=first+"-"+other,gas_ok=int(goodgas.all()),
                                      valid_gas=int(goodgas.sum()),large_change=int(bad),mean=m,
                                      total=rms(d),radial=rms(d-m),peak=max(abs(d))))
        for span in ("outer","wide"):
            for sample in ("forces","gas"):
                for first,other in pairs:
                    if first=="gas" and sample=="forces":
                        continue
                    q = first+"-"+other
                    z = [v for v in units if (v["group"],v["n"],v["cut"],v["span"],v["quantity"])==
                         (label,n,cut,span,q) and (sample=="forces" or v["gas_ok"])]
                    if not z:
                        continue
                    m = np.array([v["mean"] for v in z])
                    total,between,radial = rms([v["total"] for v in z]),rms(m),rms([v["radial"] for v in z])
                    np.testing.assert_allclose(total**2,between**2+radial**2,atol=1.e-15,rtol=1.e-12)
                    np.testing.assert_allclose(between**2,m.mean()**2+m.var(),atol=1.e-15)
                    stats.append(dict(group=label,n=n,cut=cut,span=span,sample=sample,quantity=q,count=len(z),
                                      mean=m.mean(),scatter=m.std(),total=total,offset=between,radial=radial,
                                      frac=between**2/total**2,flagged=sum(bool(v["large_change"]) for v in z)))
write("rar",cells)
write("galaxies",units)
write("budget",stats)

plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes = plt.subplots(2,3,figsize=(10.2,6.6),sharex=True,sharey="row",
                       gridspec_kw={"wspace":0,"hspace":0,"height_ratios":[1.25,1.]})
x = np.array([np.log10(t["gbar"]) for t in cells if t["n"]==512 and 7.25<=t["r"]<=9.75])
gx = np.linspace(min(x)-.18,max(x)+.18,300)
for j,(key,title) in enumerate((("native","Native gravity"),("Q","Static QUMOND"),("gas","Gas rotation"))):
    ax,bx = axes[:,j]
    ax.plot(gx,np.log10(empirical(10**gx)),ls="--",lw=1,color=".35",label="Empirical RAR")
    bx.axhline(0,ls="--",lw=1,color=".35")
    for i,(h,a) in enumerate(display.items()):
        mask = (a["r"]>=7.25)&(a["r"]<=9.75)
        lg = np.log10(a["bar"][mask])
        y = np.log10(a[key][mask])
        upper = h.startswith("m12")
        kw = dict(color="#be4815" if upper else "#1b638c",ls="-",lw=.75,alpha=.85,
                  ms=4 if upper else 3,marker="s" if upper else "o")
        ax.plot(lg,y,**kw)
        bx.plot(lg,y-np.log10(a["ref"][mask]),**kw)
    ax.text(.055,.95,title,va="top",transform=ax.transAxes)
    bx.set_xlabel(r"$\log_{10}\,[g_{\rm bar}/(\mathrm{m}\,\mathrm{s}^{-2})]$")
    for sub in (ax,bx):
        sub.tick_params(top=True,right=True)
        sub.xaxis.set_major_locator(plt.MaxNLocator(5,prune="both"))
        sub.yaxis.set_major_locator(plt.MaxNLocator(6,prune="both"))
    ax.set_xlim(gx[0],gx[-1])
axes[0,0].set_ylabel(r"$\log_{10}\,[g/(\mathrm{m}\,\mathrm{s}^{-2})]$")
axes[1,0].set_ylabel(r"$\log_{10}(g/g_{\rm ref})$")
axes[0,0].plot([],[],"o",color="#1b638c",ms=4,label="m11")
if "larger" in groups:
    axes[0,0].plot([],[],"s",color="#be4815",ms=4,label="m12")
axes[0,0].legend(loc="upper left",bbox_to_anchor=(.02,.88),ncol=3,columnspacing=.75,
                 handletextpad=.3,frameon=False,handlelength=1.15)
for ax in axes[:,0]:
    lo,hi = ax.get_ylim()
    ax.set_ylim(lo,hi+(.4 if ax is axes[0,0] else .06)*(hi-lo))
fig.subplots_adjust(left=.092,right=.987,bottom=.107,top=.98)
for ext in ("png","pdf"):
    fig.savefig("rar."+ext,dpi=165)
print("MW_RAR_VERIFIED")
