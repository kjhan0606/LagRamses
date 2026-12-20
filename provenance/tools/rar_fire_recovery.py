"""Summarize gas-based recovery of radial gravity, keeping m11h separate."""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def rows(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def save(name,data):
    with open(name+".csv","x",newline="") as f:
        w = csv.DictWriter(f,list(data[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def arr(data,k):
    return np.array([float(t[k]) for t in data])


def rms(x):
    return np.sqrt(np.mean(x*x))


def signature(t):
    return int(t["n"]),t["tracer"],float(t["width"]),float(t["height"])


def empirical(g):
    assert g.min()>0
    return g/(-np.expm1(-np.sqrt(g/1.2e-10)))


def anchor(t):
    return signature(t)==(512,"all",1.5,6.)


methods = ("rotation","pressure","steady","short","wide","quad")
replication = ("m11b","m11d","m11e","m11i","m11q")
hosts = (*replication,"m11h")
tests,headline,radial,panels = [],[],[],{}
for h in hosts:
    data = rows(h+"_accel")
    scores = rows(h+"_scores")
    assert len(data)==len(scores)==324 and all(t["host"]==h for t in data+scores)
    for n in (512,256,384):
        for tracer in ("all","neutral_proxy"):
            for b in (1.,1.5,2.):
                for H in (3.,6.,10.):
                    k = n,tracer,b,H
                    batch = [t for t in data if signature(t)==k]
                    ix = {t["method"]:t for t in scores if signature(t)==k}
                    assert set(ix)==set(methods)
                    np.testing.assert_array_equal(arr(batch,"r"),np.arange(7.25,10.,.5))
                    g = {m:arr(batch,"g_"+m) for m in (*methods,"total","Q","bar")}
                    for m in g:
                        np.testing.assert_allclose(g[m],arr(batch,m)*1.e6/3.0856775814913673e19/arr(batch,"reff"),
                                                   rtol=1.e-12,atol=0.)
                    tag = dict(host=h,pilot=int(h=="m11h"),n=n,tracer=tracer,width=b,height=H)
                    total,Q = arr(batch,"total"),arr(batch,"Q")
                    for m in methods:
                        pred = arr(batch,m)
                        e1,e2 = rms(pred-total),rms(pred-Q)
                        projection = (pred-total)@(Q-total)/((Q-total)@(Q-total))
                        np.testing.assert_allclose([e1,e2,projection,e1/rms(total)],
                            [float(ix[m][z]) for z in ("err_total","err_Q","along","relative")],atol=1.e-9,rtol=1.e-10)
                        assert (e1<e2)==(ix[m]["nearer"]=="total")
                    steady = float(ix["steady"]["err_total"])
                    assert steady>0
                    for m in ("short","wide","quad"):
                        score = ix[m]
                        tests.append(dict(**tag,method=m,steady=steady,after=score["err_total"],
                                          ratio=float(score["err_total"])/steady,nearer=score["nearer"],
                                          low=int(score["count_low"]),retrograde=int(score["retrograde"]),
                                          nonpositive=int(score["nonpositive"])))
                    if anchor(tag):
                        g["empirical"] = empirical(g["bar"])
                        panels[h] = g
                        for m in methods:
                            headline.append(dict(**tag,**{k:v for k,v in ix[m].items() if k not in tag},
                                                 accel_error=rms(g[m]-g["total"]),accel_error_Q=rms(g[m]-g["Q"]),
                                                 rms_time_term=rms(g["short"]-g["steady"])))
                        for j,t in enumerate(batch):
                            radial.append(dict(**tag,r=t["r"],reff=t["reff"],neff=t["neff"],vphi=t["vphi"],
                                               **{"g_"+m:a[j] for m,a in g.items()}))
save("primary",headline)
save("rar",radial)
save("variants",tests)
overview = []
for h in hosts:
    for tracer in ("all","neutral_proxy"):
        for m in ("short","wide","quad"):
            use = [t for t in tests if t["host"]==h and t["tracer"]==tracer and t["method"]==m]
            assert len(use)==27
            overview.append(dict(host=h,tracer=tracer,method=m,lower=sum(t["ratio"]<1 for t in use),
                                 lo=min(t["ratio"] for t in use),hi=max(t["ratio"] for t in use),
                                 nearer_total=sum(t["nearer"]=="total" for t in use),
                                 low=max(t["low"] for t in use),retrograde=max(t["retrograde"] for t in use),
                                 nonpositive=max(t["nonpositive"] for t in use)))
save("robustness",overview)
stats = []
for m in methods:
    batch = [t for t in headline if not t["pilot"] and t["method"]==m]
    assert len(batch)==5
    relative = arr(batch,"relative")
    stats.append(dict(method=m,hosts=len(batch),median=np.median(relative),minimum=relative.min(),maximum=relative.max(),
                      nearer_total=sum(t["nearer"]=="total" for t in batch),
                      low=sum(int(t["count_low"]) for t in batch),
                      nonpositive=sum(int(t["nonpositive"]) for t in batch),
                      retrograde=sum(int(t["retrograde"]) for t in batch)))
    print(stats[-1])
save("aggregate",stats)


plt.rcParams.update({"font.size":10,"legend.fontsize":10,"xtick.direction":"in",
                     "ytick.direction":"in","pdf.fonttype":42})
black,blue,orange,green,grey = "#252525","#0066ab","#c44907","#00805e","#717171"
fig,ax = plt.subplots(2,3,figsize=(10.2,6.5),sharex=True,sharey=True,gridspec_kw={"hspace":0,"wspace":0})
kinds = (("total",black,"-","Total gravity"),("Q",orange,"-.","QUMOND"),
         ("rotation",grey,"x:","Rotation"),("steady",green,"s--","Steady"),
         ("short",blue,"o-","With time term"))
lo,hi = 0.,0.
r = np.arange(7.25,10.,.5)
for i,(panel,h) in enumerate(zip(ax.flat,hosts)):
    panel.tick_params(top=True,right=True)
    panel.text(.06,.922,h+("  (pilot)" if h=="m11h" else ""),transform=panel.transAxes,weight="bold")
    panel.axhline(1.,color="0.75",lw=.8)
    g = panels[h]
    for k,color,ls,name in kinds:
        ratio = g[k]/g["empirical"]
        panel.plot(r,ratio,ls,color=color,ms=4,lw=1.8 if k in ("total","Q") else 1.25,label=name,
                   markerfacecolor="none",markeredgewidth=1.15)
        lo,hi = min(lo,ratio.min()),max(hi,ratio.max())
    if i>=3:
        panel.set_xlabel(r"$R$ (kpc)")
    if i%3==0:
        panel.set_ylabel(r"$g/g_{\rm RAR}(g_{\rm bar})$")
for i in range(3):
    ax[0,i].tick_params(labelbottom=False)
ax[0,0].set_ylim(lo-.08*(hi-lo),hi+.53*(hi-lo))
ax[0,0].set_xlim(7.08,9.92)
ax[0,0].set_xticks([7.5,8.,8.5,9.,9.5])
for i,subset in enumerate(([0,1],[2,3],[4])):
    handles,labels = ax[0,i].get_legend_handles_labels()
    ax[0,i].legend([handles[j] for j in subset],[labels[j] for j in subset],
                   loc="upper right",bbox_to_anchor=(.999,.992),frameon=False,
                   handlelength=1.55,handletextpad=.45,borderpad=.3)
fig.subplots_adjust(left=.077,bottom=.09,right=.985,top=.982)
fig.savefig("rar.pdf")
fig.savefig("rar.png",dpi=125)
plt.close(fig)

fig,(a,b) = plt.subplots(1,2,figsize=(9.2,4.8),sharey=True,gridspec_kw={"wspace":0})
y = np.arange(len(replication))
for panel,title in ((a,"Error relative to total gravity"),(b,"Error relative to model separation")):
    panel.set_yticks(y,replication)
    panel.set_ylim(4.6,-2.4)
    panel.tick_params(axis="y",left=False)
    panel.tick_params(axis="x",top=True)
    panel.set_xscale("log")
    for j in (0,2,4):
        panel.axhspan(j-.5,j+.5,lw=0,color="#f1f4f6")
    panel.text(.04,.93,title,transform=panel.transAxes,weight="bold")
    panel.axvline(1.,color="#b5b5b5",lw=1.)
for j,(k,clr,sym,name) in enumerate((("rotation",grey,"x","Rotation"),("pressure",orange,"^","With pressure"),
                                     ("steady",green,"s","Steady"),("short",blue,"o","With time term"))):
    yy = y+.16*(j-1.5)
    subset = [t for t in headline if t["method"]==k and not t["pilot"]]
    assert tuple(t["host"] for t in subset)==replication
    a.scatter(arr(subset,"relative"),yy,color=clr,marker=sym,s=33,label=name)
    b.scatter(arr(subset,"err_total")/arr(subset,"gap"),yy,color=clr,marker=sym,s=33,label=name)
a.legend(frameon=False,ncol=2,loc="upper left",bbox_to_anchor=(.0,.91),
         handletextpad=.25,columnspacing=.6,borderpad=.3)
b.text(.04,.82,"Unity marks an error as large as\nthe difference between the fields.",transform=b.transAxes)
a.set_xlabel(r"$\mathrm{rms}(E-L)/\mathrm{rms}(L)$")
b.set_xlabel(r"$\mathrm{rms}(E-L)/\mathrm{rms}(Q-L)$")
fig.subplots_adjust(left=.087,bottom=.135,right=.981,top=.979)
fig.savefig("recovery.pdf")
fig.savefig("recovery.png",dpi=130)
print("FIRE_CORE_RECOVERY_VERIFIED")
