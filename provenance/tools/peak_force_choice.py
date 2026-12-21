"""Compare spatial weighting and the physical meaning of contraction."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def rows(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


orders = rows("ordering")
blocks = rows("blocks")
rates = rows("rates")


def weights(epoch, dex):
    def select(table):
        return [row for row in table if row["epoch"] == epoch and float(row["dex"]) == dex]
    sample = {row["sample"]:row for row in select(orders) if row["comparison"] == "native"}
    all_sites, isolated = sample["all"], sample["isolated"]
    def fraction(row):
        return float(row["l_both"])/int(row["n"])
    def groups(side):
        values = [float(row["l_both"]) for row in select(blocks) if int(row["side"]) == side]
        assert len(values) == 8
        return values
    tests = [[fraction(all_sites)], groups(8), groups(16),
             [float(all_sites["equal_component_l"])], [fraction(isolated)]]
    return np.array([np.percentile(x, [0, 50, 100]) for x in tests])


def convergence():
    meta = json.loads(Path("flows.json").read_text())
    threshold = {m:meta["models"][m]["meta"]["hubble_kms_mpc"] for m in ("l","q")}
    with np.load("flow.npz", allow_pickle=False) as f:
        k = {m:threshold[m]*np.minimum(f[m+"2"][:,1], f[m+"4"][:,1]) for m in threshold}
    for row in rates:
        if row["epoch"] == "late" and float(row["dex"]) == .03:
            assert np.sum(k[row["model"]] > threshold[row["threshold_model"]]) == int(row["contracting_both"])
    return k, threshold

from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def group_sizes(p):
    if len(p) == 0:
        return []
    i, j = cKDTree(p, boxsize=256).query_pairs(8., output_type="ndarray").T
    a = coo_matrix((np.ones(len(i)), (i,j)), shape=(len(p),len(p)))
    groups, label = connected_components(a, directed=False)
    assert groups == len(np.bincount(label))
    return sorted(np.bincount(label).tolist(), reverse=True)


def compare(p, v, isolated, tol):
    good = (v>0).all(axis=(1,2))
    valid = good & (abs(np.log10(v[:,:,0]/v[:,:,1])) <= tol).all(1)
    nl, nq, ll, ql, lq, qq = v[valid].transpose(2,0,1)
    dark = ll-nl
    np.testing.assert_allclose(dark, ql-nq, atol=1.e-11, rtol=1.e-11)
    def contrast(l,q):
        return np.log10(l/q)
    z = np.stack([contrast(ll,qq),contrast(ll,lq),contrast(ql,qq)],axis=1)
    assert np.isfinite(z).all()
    keep = isolated[valid]
    saved = [r for r in orders if r["epoch"] == "late" and float(r["dex"]) == tol]
    labels = ["native_common", "gas_l", "gas_q"]
    result = {}
    for category, select in (("all", np.ones(len(z),bool)), ("isolated",keep)):
        a = z[select]
        for j, label in enumerate(labels):
            row, = [r for r in saved if r["comparison"] == label and r["sample"] == category]
            assert (len(a), ((a[:,j]>0).all(1)).sum(), ((a[:,j]<0).all(1)).sum()) == tuple(
                int(row[k]) for k in ("n", "l_both", "q_both"))
        result[category] = dict(n=len(a), median_log10_l_over_q=np.median(a,axis=0).tolist())
        for threshold in (0., .03, .1):
            high = (a>threshold).all(2)
            low = (a< -threshold).all(2)
            forward = low[:,1] & high[:,2]
            reverse = high[:,1] & low[:,2]
            result[category][str(threshold)] = dict(
                prefer_l=high.sum(0).tolist(), prefer_q=low.sum(0).tolist(),
                q_to_l=int(forward.sum()), l_to_q=int(reverse.sum()))
    return result


k,h = convergence()
summary = {}
with np.load("matches.npz",allow_pickle=False) as z, np.load("flow.npz",allow_pickle=False) as f:
    np.testing.assert_array_equal(z["xyz"],f["xyz"])
    p, v = z["xyz"], z["values"]
    for tol in (.03, .01):
        use = (abs(np.log10(v[:,:,0]/v[:,:,1])) <= tol).all(1)
        sub = p[use]
        isolated = cKDTree(sub, boxsize=256).query(sub,k=2)[0][:,1] > 8.
        if tol == .03:
            np.testing.assert_array_equal(isolated,z["nearest"]>8.)
        summary[str(tol)] = compare(sub,v[use],isolated,tol)
    for m in ("l","q"):
        for t in ("l","q"):
            sel = k[m] > h[t]
            match, = [r for r in rates if r["model"]==m and r["threshold_model"]==t
                       and r["epoch"]=="late" and float(r["dex"])==.03]
            sizes = group_sizes(p[sel])
            assert sum(sizes)==int(match["contracting_both"])
            summary[m+"_at_"+t] = sizes
summary["native_weights"] = {str(t):weights("late", t).tolist() for t in (.03, .01)}

plt.rcParams.update({"font.size":10, "mathtext.fontset":"dejavusans", "pdf.fonttype":42})
fig,(left,right) = plt.subplots(1,2,figsize=(10.35,4.2))
fig.subplots_adjust(left=.157,right=.985,top=.97,bottom=.18,wspace=.32)
blue, red, gray = "#21618c", "#af3c23", "#c9ced2"
labels = [r"Evolved gas", r"Fixed $\Lambda$CDM gas", "Fixed QUMOND gas"]
for j, category in enumerate(("all","isolated")):
    row = summary["0.03"][category]
    rr = row["0.0"]
    for i in range(3):
        y = 2-i + (.145 if not j else -.145)
        l = rr["prefer_l"][i]/row["n"]
        q = rr["prefer_q"][i]/row["n"]
        for start, length, c in ((0,l,blue),(l,1-l-q,gray),(1-q,q,red)):
            left.barh(y,100*length,height=.27,left=100*start,color=c,linewidth=0)
        if l>.13:
            left.text(50*l,y,f"{100*l:.0f}",va="center",ha="center",color="white")
        if q>.13:
            left.text(100-50*q,y,f"{100*q:.0f}",va="center",ha="center",color="white")
left.set(xlim=(0,100),ylim=(-.69,3.12),yticks=[2,1,0],yticklabels=labels,
         xlabel="Fraction of sites (%)")
left.tick_params(axis="y", length=0)
left.text(.035,.95,"Stronger at both radii",transform=left.transAxes,va="top",fontweight="bold")
for loc, name, color in ((.035,r"$\Lambda$CDM",blue),(.31,"Mixed","#626b70"),(.54,"QUMOND",red)):
    left.text(loc,.855,name,transform=left.transAxes,color=color,fontweight="bold",va="top")
left.text(.035,.024,"All sites above, isolated sites below",transform=left.transAxes)
for m,c,label in (("l",blue,r"$\Lambda$CDM"),("q",red,"QUMOND")):
    x = np.sort(k[m])
    right.step(x,np.arange(len(x),0,-1),where="pre",label=label,color=c,lw=1.8)
    right.axvline(h[m],ymax=.87,color=c,lw=1.,ls="--")
    right.text(h[m]-22,1.8e4,r"$H_{"+("L" if m=="l" else "Q")+"}$",ha="right",color=c)
right.set(yscale="log",xlim=(0,1270),ylim=(.8,1.e5),xlabel=r"Convergence threshold (km s$^{-1}$ Mpc$^{-1}$)",
          ylabel="Sites above threshold at both radii")
right.legend(frameon=False,loc="center right",bbox_to_anchor=(.965,.65))
right.text(.04,.95,r"Peculiar infall at $z\simeq 9$",va="top",transform=right.transAxes,fontweight="bold")
for ax in (left,right):
    ax.tick_params(axis="x", direction="in",top=True)
right.tick_params(axis="y",direction="in",right=True)
fig.savefig("regions.pdf")
fig.savefig("regions.png",dpi=140)
print(json.dumps(summary,indent=2,allow_nan=False))
