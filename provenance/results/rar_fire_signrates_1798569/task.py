"""Evaluate frozen m11b thresholds and signed acceleration errors by galaxy."""
import csv
import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr,ndtri


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def write(name,rows):
    with open(name+".csv","x",newline="") as f:
        w = csv.DictWriter(f,list(max(rows,key=len)),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def quantile(x,p):
    return brentq(lambda t:ndtr(t-x).mean()-p,x.min()-10,x.max()+10)


hostnames = ("m11b","m11c","m11d","m11e","m11h","m11q","m11v")
sources = ("gas","total","Q","null55","null40","null70")
limit = ndtri(.975)
with np.load("scores.npz",allow_pickle=False) as f:
    reference = f["scores"][:,:,1:,:,1,1,:4,:]
bounds,thresholds = {},[]
for bi,k in np.ndindex(2,2):
    x = reference[bi,:,k,:,3,1].ravel()
    x = x[np.isfinite(x)]
    lo,hi = [quantile(x,p) for p in (.025,.975)]
    bounds[bi,k] = lo,hi
    thresholds.append(dict(beam=bi+1,snr=(30,100)[k],n=len(x),lo=lo,hi=hi))
write("thresholds",thresholds)
fields = {}
for name in ("core","m11c","m11q","m11v"):
    for t in read(name):
        host = t.get("halo",name)
        r = float(t.get("radius",t.get("R")))
        if int(t["n"])==512 and r in (7.75,10.25):
            fields[host,r] = np.array([float(t[key]) for key in ("bar","total","Q")])
allrows,byview,comparison = [],[],[]
for number,host in enumerate(hostnames):
    with np.load(f"sample{number}.npz",allow_pickle=False) as f:
        assert str(f["host"])==host
        scores = f["scores"]
        angles = f["geom"]
    if number==0:
        np.testing.assert_allclose(scores[:,:,:,:,0,:4,:3],reference,rtol=0.,atol=1.e-8)
    supp = {(int(t["beam"]),int(t["angle"]),int(t["snr"]),t["geometry"]):t
            for t in read(f"support{number}")}
    assert len(supp)==64
    bar,L,Q = (fields[host,10.25]/fields[host,7.75]-1.)*100
    for bi,k in np.ndindex(2,2):
        beam,snr = bi+1,(30,100)[k]
        lo,hi = bounds[bi,k]
        regular = np.array([int(supp[beam,45*i,snr,"image"]["regular"]) for i in range(8)])
        base = dict(host=host,beam=beam,snr=snr,regular=int(regular.sum()))
        g = scores[bi,:,k,:,:,:,:]
        for mode,method in enumerate(("image","fixed")):
            valid = np.isfinite(g[:,:,mode,0,0])
            common = np.isfinite(g[:,:,:,0,0]).all(axis=2)
            for ai in range(8):
                row = supp[beam,45*ai,snr,method]
                assert int(row["valid"])==valid[ai].sum()
                assert int(row["regular"])==regular[ai]
                z = g[ai,:,mode,3,0]
                assert int(row["rise"])==sum(z>limit) and int(row["fall"])==sum(z<-limit)
                use = valid[ai]
                means = g[ai,use,mode,3,1]
                byview.append(dict(**base,geometry=method,angle=ai*45,regular_view=regular[ai],
                    n=len(means),pfalse=(ndtr(lo-means)+ndtr(means-hi)).mean() if len(means) else ""))
            for j,src in enumerate(sources):
                for sample,selection in (("available",valid),("common",common)):
                    tag = dict(**base,geometry=method,sample=sample,source=src,n=int(selection.sum()))
                    z,mu,sig,y,both,amp = g[:,:,mode,j,:][selection].T
                    if not len(z):
                        allrows.append(tag)
                        continue
                    assert np.all(both>=sig)
                    np.testing.assert_allclose(z*sig,y*both,atol=1.e-9)
                    pr,pf = ndtr(mu-hi).mean(),ndtr(lo-mu).mean()
                    if src=="null55" and number==0 and mode==0 and sample=="available":
                        np.testing.assert_allclose([pr,pf],[.025,.025],atol=1.e-10)
                    geom = angles[bi,:,k][selection]
                    allrows.append(dict(**tag,lo=lo,hi=hi,nominal=(ndtr(mu-limit)+ndtr(-limit-mu)).mean(),
                            rise=pr,fall=pf,either=pr+pf,nrise=int(sum(z>hi)),nfall=int(sum(z<lo)),
                            delta_rise=int(sum(y>limit)),delta_fall=int(sum(y<-limit)),
                            delta_either=np.mean(abs(y)>limit),z50=np.median(mu),sigma=np.median(sig),
                            sigma_both=np.median(both),amplitude=np.median(amp),
                            abs_inc=np.median(abs(geom[:,0]-60)) if mode==0 else 0.,
                            abs_pa=np.median(abs(geom[:,1])) if mode==0 else 0.))
        comparison.append(dict(**base,bar=bar,total=L,Q=Q))
write("rates",allrows)
write("views",byview)
write("intrinsic",comparison)

def select(**tag):
    return [t for t in allrows if all(t[k]==v for k,v in tag.items()) and t["n"]]


def percentage(group,key):
    return np.mean([t[key] for t in group])*100 if group else ""


summary = []
for beam in (1,2):
    for snr in (30,100):
        for sample in ("available","common"):
            for geometry in ("image","fixed"):
                for src in sources:
                    group = select(beam=beam,snr=snr,geometry=geometry,sample=sample,source=src)
                    for subset,subset_hosts in (("core",("m11d","m11e","m11h","m11q")),
                                                ("mhd",("m11c","m11v")),("transfer",hostnames[1:])):
                        g = [t for t in group if t["host"] in subset_hosts]
                        summary.append(dict(beam=beam,snr=snr,sample=sample,geometry=geometry,
                            source=src,subset=subset,hosts=len(g),n=sum(t["n"] for t in g),
                            **{k:percentage(g,k) for k in ("nominal","rise","fall","either","delta_either")}))
write("summary",summary)
print("beam host regular n common nominal transfer delta joint-image joint-fixed false-rise false-fall")
for beam in (1,2):
    for h in hostnames:
        def at(method,sample):
            return select(beam=beam,snr=100,host=h,source="null55",geometry=method,sample=sample)
        a = at("image","available")
        i,f = at("image","common"),at("fixed","common")
        if not a:
            print(beam,h,"no supported pair")
            continue
        t, = a
        print(beam,h,t["regular"],t["n"],i[0]["n"] if i else 0,
              *(round(100*t[key],2) for key in ("nominal","either","delta_either")),
              *(round(x[0]["either"]*100,2) if x else "-" for x in (i,f)),
              round(100*t["rise"],2),round(100*t["fall"],2))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes = plt.subplots(1,2,figsize=(8.4,4.4),sharey=True,gridspec_kw={"wspace":0.})
fig.subplots_adjust(left=.11,right=.98,top=.98,bottom=.145)
top = max([t["either"] for t in select(snr=100,source="null55",sample="common")]+[.1])*100
for ax,beam in zip(axes,(1,2)):
    ax.axvline(5,color=".55",linestyle=":",lw=1)
    ax.axhline(1.5,color=".85",lw=.8)
    ax.axhline(5.5,color=".85",lw=.8)
    for j,h in enumerate(("m11b","m11d","m11e","m11h","m11q","m11c","m11v")):
        def get(name):
            return select(snr=100,source="null55",sample="common",geometry=name,host=h,beam=beam)
        a,b = get("image"),get("fixed")
        y = 6-j
        if a and b:
            u,v = a[0]["either"]*100,b[0]["either"]*100
            ax.plot([u,v],[y,y],color=".65",lw=1,zorder=1)
            ax.scatter(u,y,s=42,color="#b64914",label="Fitted orientation" if not j else None,zorder=3)
            ax.scatter(v,y,s=54,marker="s",edgecolor="#195886",facecolor="none",
                       label="True orientation" if not j else None,zorder=4)
        else:
            ax.text(top*.45,y,"No common fits",va="center")
    ax.set(ylim=(-.6,8.45),yticks=np.arange(7),yticklabels=["m11v","m11c","m11q","m11h","m11e","m11d","m11b"],
           xlim=(-.04*top,top*1.08),xlabel="False alarm rate (%)")
    ax.tick_params(top=True,right=True)
    ax.text(.96,.93,f"{beam} kpc beam",ha="right",va="top",transform=ax.transAxes)
    ax.legend(loc="upper left",frameon=True,edgecolor="none",facecolor="white",framealpha=1,
              labelspacing=.45,handletextpad=.25,borderaxespad=.45)
for extension in ("png","pdf"):
    fig.savefig("transfer."+extension,dpi=165)

print("FIRE_SIGN_RATES_VERIFIED")
