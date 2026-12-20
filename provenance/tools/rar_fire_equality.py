"""Evaluate geometry at fixed baryonic acceleration and show the radial branches."""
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


fractions = [0., .25, .5, .75, 1.]
pairs = [(7.75, 9.75), (7.75, 10.25), (8.25, 10.25)]
contrasts, checks, locations = [], [], []
roots = read("roots")
for cfg in ("wide", "fine", "outer"):
    data = read(cfg+"_curves")
    layers = read(cfg+"_shells")
    mass = np.array([float(t["fitted"]) for t in layers])
    seed = np.array([float(t["initial"]) for t in layers])
    assert mass.min() > 0 and seed.min() > 0
    np.testing.assert_allclose(mass.sum(),seed.sum(),rtol=1.e-9)
    values = {(float(t["fraction"]),float(t["radius"])):t for t in data}
    assert len(values)==len(data)==225
    radii = np.arange(6.,11.501,.125)
    def series(f, k):
        return np.array([float(values[f,r][k]) for r in radii])
    for f in fractions:
        g = series(f,"bar")
        q = series(f,"Q")
        exact = series(f,"anchor") == 1
        np.testing.assert_array_equal(radii[exact],np.arange(7.25,10.751,.5))
        # All radii where we have imposed equality are compared separately
        # from interpolation locations in between.
        band = (radii >= 7.25) & (radii <= 10.75)
        diff = abs(g / series(1.,"bar") - 1.)
        linear = (1-f)*series(0.,"bar")+f*series(1.,"bar")
        np.testing.assert_allclose(g,linear,rtol=1.e-9,atol=0)
        assert diff[exact].max() < 1.e-8
        checks.append(dict(config=cfg,fraction=f,mass=mass.sum(),min_adjustment=min(mass/seed),
                           max_adjustment=max(mass/seed),max_anchor=diff[exact].max(),
                           max_between=diff[band & ~exact].max(),
                           max_spherical_departure=np.max(abs(q[exact]/series(f,"scalar")[exact]-1))))
        for a,b in pairs:
            def logdiff(k):
                return np.log10(float(values[f,b][k])/float(values[f,a][k]))
            contrasts.append(dict(config=cfg,fraction=f,a=a,b=b,bar=logdiff("bar"),Q=logdiff("Q"),
                                  scalar=logdiff("scalar"),Q_minus_scalar=logdiff("Q")-logdiff("scalar")))
    for m in ("disc","sphere"):
        rows = [t for t in roots if t["config"]==cfg and t["mode"]==m]
        assert {int(t["angles"]) for t in rows} == {256,512,2048}
        row, = [t for t in rows if int(t["angles"])==2048]
        record = dict(config=cfg,mode=m,a=row["a"],b=row["b"],separation=row["separation"],
                      matched_g=row["matched_g"],change_pct=row["percent"],log_ratio=row["log_ratio"],
                      worst_mismatch=max(float(t["mismatch"]) for t in rows),
                      spread_kpc=np.ptp([float(t["a"]) for t in rows]),
                      spread_dex=np.ptp([float(t["log_ratio"]) for t in rows]))
        locations.append(record)
        print(*record.values())
    if cfg == "fine":
        fine = {(f,k): series(f,k) for f in fractions for k in ("bar","Q","scalar")}

save("contrasts",contrasts)
save("checks",checks)
save("locations",locations)
for k in ("max_anchor","max_between"):
    print(k,max(t[k] for t in checks))

plt.rcParams.update({"font.size":10, "pdf.fonttype":42, "axes.linewidth":.75})
fig, (left,right) = plt.subplots(1,2,figsize=(8.7,4.),sharey=True)
fig.subplots_adjust(left=.105, right=.985, bottom=.165, top=.975, wspace=0)
colors = ["#29548a","#5086ad","#228476","#b58535","#b44521"]
choose = (radii>=7.75) & (radii<=10.25)
markers = np.isin(radii[choose],[7.75,8.25,9.75,10.25])
for i,f in enumerate(fractions):
    g = fine[f,"bar"][choose]*1.e13
    q = fine[f,"Q"][choose]*1.e11
    desc = ["Sphere","25%","50%","75%","Disc"][i]
    for ax,x in [(left,radii[choose]),(right,g)]:
        ax.plot(x,q,color=colors[i],lw=1.7 if i in (0,4) else 1.15,label=desc)
        ax.plot(x[markers],q[markers],"o",ms=3.5,color=colors[i])
left.set(xlim=(7.56,10.44), xticks=[7.75,8.25,8.75,9.25,9.75,10.25],
         xlabel="Radius (kpc)", ylabel=r"$g_{\rm Q}\ (10^{-11}\,\mathrm{m\,s^{-2}})$")
left.legend(loc="upper left",frameon=False,ncol=3,columnspacing=.8,handlelength=1.35,
            handletextpad=.4,fontsize=10)
right.set(xlim=(8.135,8.63),xticks=[8.2,8.3,8.4,8.5,8.6],
          xlabel=r"$g_{\rm bar}\ (10^{-13}\,\mathrm{m\,s^{-2}})$")
point, = [t for t in roots if t["config"]=="fine" and t["mode"]=="disc" and int(t["angles"])==2048]
x = float(point["matched_g"])*1.e13
lo,hi = [float(point[k])*1.e11 for k in ("inner_Q","outer_Q")]
right.annotate("", xy=(x,hi),xytext=(x,lo),
               arrowprops=dict(arrowstyle="<->",color="#282828",lw=1.1))
right.text(x+.012,(hi+lo)*.5,f'{float(point["percent"]):.1f}%',va="center",fontsize=10)
right.text(.95,.94,"m11b",ha="right",va="top",transform=right.transAxes,fontsize=10,weight="bold")
for ax in (left,right):
    ax.set_ylim(.908,1.113)
    ax.set_yticks(np.arange(.92,1.101,.04))
    ax.tick_params(direction="in",top=True,right=True)
    ax.grid(axis="y",color=".91",lw=.5)
    ax.set_axisbelow(True)
fig.savefig("equalforce.png",dpi=170)
fig.savefig("equalforce.pdf")
print("FIRE_EQUALITY_VERIFIED")
