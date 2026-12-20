"""Compare velocities and radial shape under distance and H I aperture changes."""
import csv
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def write(name, rows):
    with open(name+".csv", "x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def table(name):
    return np.genfromtxt(name+".csv", delimiter=",", names=True, dtype=None, encoding="utf8")


a = np.arange(60, 391, 30)
data = np.loadtxt("iorio.txt")
obs = data[np.isin(data[:, 0], a)]
np.testing.assert_array_equal(obs[:, 0], a)
v, err = obs[:, [6, 7]].T
t = table("fields")
old = table("scores")
ref = {(x["mesh"], x["h"], x["ml"], x["model"]): x for x in old
       if x["cov"]=="diagonal" and x["data"]=="circular"}
groups = sorted(set(zip(t["mesh"], t["h"], t["ml"], t["edge"])))
assert len(groups)==36
rows, residuals, plot = [], [], {}
for D, halo in [(4.04, table("recovered")), (3.70, table("halo"))]:
    r = a*(D*1000*np.pi/648000)
    np.testing.assert_array_equal(halo["angle"], a)
    np.testing.assert_allclose(halo["kpc"], r)
    for mesh, h, ml, edge in groups:
        s = t[(t["mesh"]==mesh)&(t["h"]==h)&(t["ml"]==ml)&(t["edge"]==edge)]
        np.testing.assert_array_equal(s["angle"], a)
        vb = s["vb"]*np.sqrt(D/4.04)
        pred = {"Q": s["vq"]*np.sqrt(D/4.04)}
        for law in ("sphere", "plane114_104"):
            pred[law] = np.sqrt(vb**2 + halo[law]*r*(3.0856775814913673e19/1.e18))
        offset = np.log10((vb[[6,7]]/vb[[3,4]])**2*a[[3,4]]/a[[6,7]])
        for law, p in pred.items():
            k = dict(mpc=D, mesh=int(mesh), h=h, ml=ml, edge=str(edge), model=law)
            u = p[[6,7]]-np.sqrt(a[[6,7]]/a[[3,4]])*p[[3,4]]
            diff = p-v
            # The fitted speed scale below is a shape diagnostic only.
            # All primary comparisons use the original speeds.
            gain = (v@p)/(p@p)
            shape = gain*p-v
            rms = np.sqrt(np.mean(diff**2))
            shape_rms = np.sqrt(np.mean(shape**2))
            np.testing.assert_allclose(shape@p, 0., atol=1.e-10)
            np.testing.assert_allclose(rms**2, shape_rms**2+(1-gain)**2*np.mean(p**2))
            if D==4.04 and edge=="cut":
                q = ref[mesh,h,ml,law]
                np.testing.assert_allclose([rms, diff.mean(), *u],
                                           [q["rms"], q["bias"], q["U1"], q["U2"]], atol=1.e-10)
            if mesh==1024 and h==.2 and ml==.5:
                plot[D, law, str(edge)] = diff
            rows.append(dict(**k, rms=rms, bias=diff.mean(), minimum=diff.min(), maximum=diff.max(),
                             rms_to330=np.sqrt(np.mean(diff[:-2]**2)), last=diff[-1],
                             gain=gain, shape_rms=shape_rms, U1=u[0], U2=u[1],
                             offset1=offset[0], offset2=offset[1], both=bool(max(abs(offset))<=.05)))
            for j, ang in enumerate(a):
                residuals.append(dict(**k, angle=ang, vb=vb[j], vc=v[j], ec=err[j],
                                      speed=p[j], error=diff[j], shape_error=shape[j]))

assert len(rows)==216
write("metrics", rows)
write("residuals", residuals)
idx = {(x["mpc"], x["mesh"], x["h"], x["ml"], x["edge"], x["model"]): x for x in rows}


def span(values):
    return [float(min(values)), float(max(values))]


report = {}
for law in ("Q", "sphere", "plane114_104"):
    records = [x for x in rows if x["model"]==law and x["mesh"]==1024 and x["edge"]!="cut"]
    pairs = [x for x in records if x["both"]]
    def control(x, edge=None, mesh=None):
        return idx[x["mpc"], mesh or 1024, x["h"], x["ml"], edge or x["edge"], law]
    report[law] = dict(n=len(records), matched=len(pairs),
                       ranges={k:span([x[k] for x in records])
                               for k in ("rms","bias","minimum","last","gain","shape_rms","U1","U2")},
                       matched_U=[span([x[k] for x in pairs]) for k in ("U1","U2")],
                       edge_shift={k:span([x[k]-control(x,edge="cut")[k] for x in records])
                                   for k in ("last","U1","U2","rms")},
                       max_mesh_shift={k:max(abs(x[k]-control(x,mesh=512)[k]) for x in records)
                                       for k in ("last","U1","U2","rms")})
    if law=="Q":
        for x in records:
            y = idx[4.04, 1024, x["h"], x["ml"], x["edge"], law]
            np.testing.assert_allclose(x["shape_rms"], y["shape_rms"], atol=1.e-12)
        for k in ("rms","rms_to330","shape_rms"):
            gaps = [idx[x["mpc"], 1024, x["h"], x["ml"], x["edge"], "plane114_104"][k]-x[k]
                    for x in records]
            report[law]["plane_minus_Q_"+k] = span(gaps)
print(json.dumps(report, indent=2, allow_nan=False))

plt.rcParams.update({"font.size":11, "xtick.direction":"in", "ytick.direction":"in"})
fig, axes = plt.subplots(2, 1, figsize=(6.6, 6.6), sharex=True, sharey=True)
fig.subplots_adjust(left=.14, bottom=.1, top=.98, right=.98, hspace=0)
for ax, D in zip(axes, (4.04, 3.70)):
    ax.fill_between(a, -err, err, color=".90")
    ax.axhline(0, color=".35", lw=.8)
    for law, color, title in (("plane114_104","#B23A09","Disc + m11b"), ("Q","#145D98","QUMOND")):
        line = plot[D, law, "cut"]
        lo, hi = sorted([plot[D, law, k] for k in ("natural", "robust")], key=lambda x:x[-1])
        ax.plot(a, line, color=color, ls=":", lw=1.7)
        ax.fill_between(a, lo, hi, color=color, alpha=.28)
        ax.plot(a, hi, color=color, lw=1.4, label=title)
        ax.plot(a, lo, color=color, lw=1.4)
    ax.text(.035, .90, f"DDO 154    {D:.2f} Mpc", transform=ax.transAxes)
    ax.set(xlim=(46,404), ylim=(-14,21), xticks=a, yticks=[-10,-5,0,5,10,15])
    ax.tick_params(top=True, right=True)
axes[0].legend(frameon=False, loc="lower left", ncol=2, fontsize=11)
axes[1].text(.035, .06, "Dotted curves omit H I beyond 397.5 arcsec", transform=axes[1].transAxes)
axes[1].set_xlabel("Radius (arcsec)")
fig.text(.034,.54,r"$V_{\rm model}-V_{\rm obs}$ (km s$^{-1}$)", rotation=90, va="center")
fig.savefig("sensitivity.pdf")
fig.savefig("sensitivity.png", dpi=150)
