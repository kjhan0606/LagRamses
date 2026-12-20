"""Check how well a constant-acceleration calibration transfers between views of m11b."""
import csv
import numpy as np
from scipy.special import ndtr,ndtri
from scipy.optimize import brentq


def write(name,rows):
    with open(name+".csv","x",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def quantile(mu,p):
    return brentq(lambda q:np.mean(ndtr(q-mu))-p,mu.min()-10,mu.max()+10)


def rates(z,mu,lo,hi):
    return dict(n=len(z),rise=int(sum(z>hi)),fall=int(sum(z<lo)),
                p_rise=ndtr(mu-hi).mean(),p_fall=ndtr(lo-mu).mean())


def rows_of(table,tag):
    return [r for r in table if all(r[k]==v for k,v in tag.items())]


with np.load("scores.npz",allow_pickle=False) as data:
    scores = data["scores"]
assert scores.shape==(2,8,3,128,3,3,6,3)
with open("sign.csv") as f:
    prior = list(csv.DictReader(f))
sources = ("gas","total","Q","null","total_cell","Q_cell")
methods = ("direct","image","known")
pairs = ((7.75,9.75),(7.75,10.25),(8.25,10.25))
summaries,views = [],[]
for bi,k,pair,m in np.ndindex(2,3,3,3):
    sample = scores[bi,:,k,:,pair,m,:,:]
    good = np.isfinite(sample[:,:,3,0])
    assert np.array_equal(np.isfinite(sample).all(axis=(-1,-2)),good)
    inner,outer = pairs[pair]
    base = dict(beam=bi+1,snr=(10,30,100)[k],inner=inner,outer=outer,method=methods[m])
    # Each test direction is paired with its opposite. The training set
    # contains the other six views and only the constant-acceleration injection.
    for a in range(8):
        train = np.arange(8)%4!=a%4
        pool = sample[train,:,3,1][good[train]]
        lo,hi = [quantile(pool,p) for p in (.025,.975)]
        for j,source in enumerate(sources):
            z,mu,sigma = sample[a,good[a],j].T
            assert len(z)>0
            views.append(dict(**base,angle=a*45,source=source,lo=lo,hi=hi,
                              **rates(z,mu,lo,hi),median_sigma=np.median(sigma)))

    for j,source in enumerate(sources):
        tag = dict(**base,source=source)
        group = rows_of(views,tag)
        assert len(group)==8
        trials = sample[:,:,j,:][good]
        z,mu,sigma = trials.T
        prev, = [r for r in prior if all(r[key]==str(value) for key,value in tag.items())]
        limit = ndtri(.975)
        raw = rates(z,mu,-limit,limit)
        assert raw["n"]==int(prev["valid"])
        for key in ("rise","fall","p_rise","p_fall"):
            np.testing.assert_allclose(raw[key],float(prev[key]),atol=1.e-12,rtol=0.)
        def prob(key):
            return sum(t["n"]*t[key] for t in group)/len(trials)
        def span(key):
            return min(t[key] for t in group),max(t[key] for t in group)
        pr,pf = prob("p_rise"),prob("p_fall")
        if m==2 and source=="null":
            np.testing.assert_allclose([pr,pf],[.025]*2,rtol=0.,atol=1.e-10)
        summaries.append(dict(**tag,**raw,cal_rise=pr,cal_fall=pf,
                              cal_nrise=sum(t["rise"] for t in group),cal_nfall=sum(t["fall"] for t in group),
                              min_rise=span("p_rise")[0],max_rise=span("p_rise")[1],
                              min_fall=span("p_fall")[0],max_fall=span("p_fall")[1],
                              sigma=np.median(sigma),median_z=np.median(mu)))
write("calibrated",summaries)
write("views",views)
for t in summaries:
    if (t["inner"],t["outer"])!=(7.75,10.25):
        continue
    if t["method"]=="image" or t["source"]=="null":
        print(t["beam"],t["snr"],t["method"],t["source"],t["n"],
              *(round(100*t[k],2) for k in ("p_rise","p_fall","cal_rise","cal_fall")),
              round(t["sigma"],3),round(t["median_z"],3))

# A change in the normalization of the null multiplies its conditional
# mean by the same factor. Keep the calibration fixed at 55 km/s.
robust = []
for row in views:
    if row["source"]!="null" or (row["inner"],row["outer"])!=(7.75,10.25):
        continue
    a = row["angle"]//45
    j = (10,30,100).index(row["snr"])
    m = methods.index(row["method"])
    means = scores[row["beam"]-1,a,j,:,1,m,3,1]
    means = means[np.isfinite(means)]
    for v in (40.,55.,70.):
        mu = means*(v/55.)
        rise = ndtr(mu-row["hi"]).mean()
        fall = ndtr(row["lo"]-mu).mean()
        if v==55.:
            np.testing.assert_allclose([rise,fall],[row["p_rise"],row["p_fall"]],rtol=0.,atol=1.e-12)
        robust.append(dict(beam=row["beam"],snr=row["snr"],method=row["method"],angle=row["angle"],
                           speed=v,n=len(mu),rise=rise,fall=fall))
write("amplitude",robust)
for beam in (1,2):
    for snr in (10,30,100):
        for speed in (40.,55.,70.):
            sel = rows_of(robust,dict(beam=beam,snr=snr,method="image",speed=speed))
            p = np.array([t["rise"]+t["fall"] for t in sel])
            print("null",beam,snr,speed,"mean and extreme views",*np.round(
                100*np.array([np.average(p,weights=[t["n"] for t in sel]),min(p),max(p)]),3))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes = plt.subplots(1,2,figsize=(8.2,4.1),sharey=True,gridspec_kw={"wspace":0.})
fig.subplots_adjust(left=.095,right=.984,top=.975,bottom=.15)
for ax,beam in zip(axes,(1,2)):
    tag = dict(inner=7.75,outer=10.25,method="image",beam=beam)
    for name,label,field,c,m,ls in (
            ("Q_cell","QUMOND (+)","cal_rise","#bb4814","o","-"),
            ("total_cell","Baryons + DM (−)","cal_fall","#145d94","D","-"),
            ("gas","FIRE gas (−)","cal_fall","#128375","x","--"),
            ("null","Constant g (±)","both","#655478","s",":")):
        x = rows_of(summaries,dict(**tag,source=name))
        x.sort(key=lambda t:t["snr"])
        assert [t["snr"] for t in x]==[10,30,100]
        y = [t["cal_rise"]+t["cal_fall"] if field=="both" else t[field] for t in x]
        ax.plot([0,1,2],np.array(y)*100,ls,color=c,marker=m,label=label,lw=1.45,ms=5)
    ax.tick_params(right=True,top=True)
    ax.set(xticks=[0,1,2],xticklabels=["10","30","100"],xlim=(-.2,2.2),ylim=(-4,132),
           yticks=np.arange(0,101,20),xlabel="Peak S/N")
    ax.text(.95,.94,f"{beam} kpc beam",transform=ax.transAxes,ha="right",va="top")
    ax.legend(loc="upper left",frameon=False,handlelength=1.6,handletextpad=.45,labelspacing=.32)
axes[0].set_ylabel("Detection rate (%)")
for ext in ("pdf","png"):
    fig.savefig("sign."+ext,dpi=165)
print("M11B_TAILS_VERIFIED")
