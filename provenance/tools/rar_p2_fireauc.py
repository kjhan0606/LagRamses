"""Paired intervals for the full versus quadratic log-ratio AUC."""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rng = np.random.default_rng(7211226)
d = np.load("stats.npz",allow_pickle=False)
with open("summary.csv") as f:
    original = list(csv.DictReader(f))

def prob(x,y):
    return (x>y)+.5*(x==y)

def estimate(value,weights):
    # Sort the two control series once. With probability weights w
    # on the original independent draws, subtract all same-draw
    # comparisons and divide by the remaining pair probability.
    n = value.shape[1]
    assert value.shape==(4,n) and np.isfinite(value).all()
    denom = 1.-np.sum(weights**2,axis=1)
    assert np.min(denom)>0
    total = np.zeros(len(weights))
    for y in value[2:]:
        order = np.argsort(y)
        cdf = np.column_stack((np.zeros(len(weights)),np.cumsum(weights[:,order],axis=1)))
        for x in value[:2]:
            l = np.searchsorted(y[order],x,side="left")
            r = np.searchsorted(y[order],x,side="right")
            p = .5*(cdf[:,l]+cdf[:,r])-weights*prob(x,y)
            total += .25*np.sum(weights*p,axis=1)/denom
    return total

def verify():
    # Ties, paired draws and a duplicated bootstrap observation.
    val = np.array([[0,1,3],[2,0,1],[2,2,0],[0,2,1]],float)
    for idx in ([0,1,2],[0,0,2]):
        w = np.bincount(idx,minlength=3)/3.
        direct = [prob(a[i],b[j]) for a in val[:2] for b in val[2:]
                  for i in idx for j in idx if i!=j]
        np.testing.assert_allclose(estimate(val,w[None]),np.mean(direct))
verify()
out = []
for key,sample in dict.fromkeys((r["key"],r["sample"]) for r in original):
    rows = [r for r in original if r["key"]==key and r["sample"]==sample]
    base = key+"_"+sample
    ids = d[base+"_test"]
    n = len(ids)
    assert n==len(np.unique(ids)) and n>=40 and len(rows)==9
    w = np.vstack([np.ones(n),rng.multinomial(n,np.ones(n)/n,size=2000)])/n
    a = {}
    for r in rows:
        feature,fit = r["feature"],r["fit"]
        val = d[base+"_"+feature+"_"+fit]
        a[feature,fit] = estimate(val,w)
        np.testing.assert_allclose(a[feature,fit][0],float(r["auc"]),atol=1.e-12,rtol=0.)
    for fit in ["NFW",*sample.split("_")]:
        v = a["lines",fit]
        row = dict(key=key,sample=sample,fit=fit,name=rows[0]["name"],n=n)
        for label,metric in dict(lines=v,moment=a["moment",fit],outer=a["outer",fit],
                minus_NFW=v-a["lines","NFW"],minus_moment=v-a["moment",fit],
                minus_outer=v-a["outer",fit]).items():
            row[label] = metric[0]
            row[label+"_lo"],row[label+"_hi"] = np.quantile(metric[1:],[.025,.975])
        out.append(row)
with open("intervals.csv","x") as f:
    table = csv.DictWriter(f,fieldnames=list(out[0]),lineterminator="\n")
    table.writeheader()
    table.writerows(out)

# All three galaxies with an m11i/m11e comparison use DR1.
import json
from pathlib import Path

def table(name):
    with open(name+".csv") as src:
        return list(csv.DictReader(src))

def dump(name,records):
    with open(name+".csv","x") as f:
        wr = csv.DictWriter(f,fieldnames=list(records[0]),lineterminator="\n")
        wr.writeheader()
        wr.writerows(records)

def load(name):
    return np.load(name+".npz",allow_pickle=False)

fields = [r for r in table("pairs") if r["first"]=="m11i" and r["second"]=="m11e" and r["score"]=="1"]
assert {r["key"] for r in fields}=={str(i)+"_constant_sfr_broad" for i in (2,4,5)}
source,ops,bank,draw = map(load,("force","operator","spectra","DR1-draws"))
order = json.loads(Path("DR1-contract.json").read_text())["candidate_order"]
rng = np.random.default_rng(20261220)
dispersion = [7.,10.,13.]
sigma = rng.choice(dispersion,4096)
pressure,cut = [],[]
for row in fields:
    name,key = row["name"],row["key"]
    i,p = key.split("_",1)
    raw = bank[key+"_raw"]
    radii,radial,slope,light = [ops[k+i] for k in ("radius","radial","slope","intensity")]
    light = light/light.sum()
    star, = [float(x["enclosed_stellar_mass_per_DA_Mpc2"]) for x in table("DR1_stellar")
             if x["name"]==name and x["prior"]==p and x["template_lines"]=="1"]
    distance = draw[f"candidate{order.index(name)}_{p}_distance_mpc"][raw]
    rmax = distance*radii.max()*1.e3/206264.806247
    joint = (rmax<=20)&(distance*radii.min()*1.e3/206264.806247>=.01)
    for tag in ("m11i","m11e"):
        mass = json.loads(Path(tag+".json").read_text())["Mstar90"]
        joint &= abs(np.log10(star*distance**2/mass))<=.3
    at = np.flatnonzero(joint)
    assert len(at)==int(row["joint"])
    b = np.interp(radial,np.r_[0.,source["radius"]],np.r_[0.,source[key+"_fine"][0]])*3.0856775814913673e13
    both = np.ones(len(at),bool)
    common_limit = np.full(len(at),np.inf)
    for tag in ("m11i","m11e"):
        halo = load(tag)
        crit,flux,worst,where,outer = [],[],[],[],[]
        for t in at:
            r = distance[t]*radii*1.e3/206264.806247
            v2 = r*b+4.30091727003628e-6*np.interp(r,halo["radius"],halo["dm_mass"])/r
            assert v2.min()>0
            lim = np.divide(v2,-slope,out=np.full_like(r,np.inf),where=slope<0)
            k = np.argmin(lim)
            crit.append(np.sqrt(lim[k]))
            worst.append(radial[k])
            where.append(r[k])
            fail = v2+sigma[raw[t]]**2*slope<=0.
            flux.append(light[fail].sum())
            outer.append(light[fail&(radial>=3.)].sum())
        crit,flux,worst,where,outer = map(np.array,(crit,flux,worst,where,outer))
        ok = sigma[raw[at]]<crit
        assert np.array_equal(ok,flux==0)
        j = list(bank["models"]).index(tag)
        np.testing.assert_array_equal(ok,bank[key+"_valid"][j,at])
        both &= ok
        common_limit = np.minimum(common_limit,crit)
        for s in dispersion:
            chosen = sigma[raw[at]]==s
            fail = chosen & ~ok
            def median(x):
                return float(np.median(x[fail])) if fail.any() else ""
            pressure.append(dict(name=name,halo=tag,sigma=s,n=chosen.sum(),failed=fail.sum(),
                critical_median=np.median(crit[chosen]) if chosen.any() else "",
                critical_R_beams=median(worst),critical_R_kpc=median(where),
                invalid_flux=median(flux),invalid_flux_outside_three_beams=median(outer)))
    assert both.sum()==int(row["valid"])
    for s in dispersion:
        m = sigma[raw[at]]==s
        cut.append(dict(name=name,sigma=s,n=m.sum(),survive=both[m].sum(),joint=len(at),
                        all_with_this_dispersion=(s<common_limit).sum(),median_limit=np.median(common_limit)))
dump("pressure",pressure)
dump("cut",cut)

plt.rcParams.update({"font.size":10,"pdf.fonttype":42})
fig,axes = plt.subplots(1,3,figsize=(9,3.7),sharey=True)
fig.subplots_adjust(left=.054,bottom=.17,right=.986,top=.98,wspace=0)
for ax,field in zip(axes,fields):
    rows = [a for a in out if a["sample"]=="m11i_m11e" and a["key"]==field["key"]]
    assert [a["fit"] for a in rows]==["NFW","m11i","m11e"]
    y = np.arange(3)[::-1]
    for shift,label,color,marker,title in [
        (.15,"lines","#215893","o","Spectra"),(-.15,"moment","#c05a15","s","Moments")]:
        x,lo,hi = [np.array([a[label+suffix] for a in rows]) for suffix in ("","_lo","_hi")]
        assert lo.min()>.32 and hi.max()<.98
        ax.hlines(y+shift,lo,hi,color=color,lw=1.5)
        ax.plot(x,y+shift,marker,ms=4,label=title,color=color)
    ax.set(xlim=(.32,.98),ylim=(-.5,3.35),xticks=[.4,.5,.6,.7,.8,.9],xlabel="AUC")
    ax.set_yticks(y,["NFW","m11i","m11e"])
    ax.tick_params(direction="in",right=True,top=True)
    ax.axvline(.5,ymax=.75,ls=":",color=".55",lw=.8,zorder=0)
    ax.text(.04,.96,field["name"].split()[1][:7]+"\n"+field["test"]+" draws",va="top",transform=ax.transAxes)
    ax.legend(loc="upper right",frameon=False,handletextpad=.25,handlelength=1)
for ext in ("pdf","png"):
    fig.savefig("comparison."+ext,dpi=180)
print("HALO_AUC_VERIFIED")
