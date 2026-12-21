"""Leave out entire galaxies when predicting the vertical stellar moment."""
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def read(path):
    return np.genfromtxt(path, names=True, delimiter=",", dtype=None, encoding="utf8")


def write(name, rows):
    with open(name+".csv", "x") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


names = ["m11b","m11c","m11d","m11e","m11h","m11i","m11q","m11v"]
mhd = {"m11c","m11v"}

def keys(a):
    return {(t["host"],t["r"],t["h"]):t for t in a}


def predict(target, donor_ratios, raw_r, br, bz, mode):
    # The caller passes only the other seven donors and the permitted target inputs.
    assert target not in donor_ratios and len(donor_ratios)==7
    if mode=="core":
        use = [y for k,y in donor_ratios.items() if k not in mhd]
        assert len(use)==(6 if target in mhd else 5)
    else:
        use = list(donor_ratios.values())
    ratio = np.median(use)
    return ratio, bz+ratio*(raw_r-br)


ratios, measured, inputs, vet, controls = {}, {}, {}, {}, {}
for j,donor in enumerate(names):
    t = read(f"ratios{j}.csv")
    assert len(t)==312 and all(t["donor"]==donor)
    ratios[donor] = keys(t)
    assert len(ratios[donor])==312
    for k in ("grid256","grid384","grid512","half_angles","half_nodes","sphere"):
        assert np.isfinite(t[k]).all()
        np.testing.assert_allclose(t[k]*t[k+"_r"],t[k+"_z"],atol=1.e-10)
    joint = read(f"joint{j}.csv")
    grids = read(f"grids{j}.csv")
    old = read(f"old{j}.csv")
    assert len(joint)==len(old)==39 and len(grids)==117
    measured.update(keys(joint))
    vet.update(keys(old))
    for n in (256,384,512):
        subset = grids[grids["n"]==n]
        for key,row in keys(subset).items():
            inputs[key,n] = (row["raw_r"],row["br"],row["bz"])
            controls[key,n] = row
assert len(measured)==312 and len(inputs)==936
# Freeze donor predictions for the full sample before using any score.
projections = {}
variants = dict(grid512=512,grid256=256,grid384=384,half_nodes=512,half_angles=512,sphere=512)
for key in sorted(measured):
    name = key[0]
    for label,n in variants.items():
        others = {k:g[key][label] for k,g in ratios.items() if k!=name}
        for mode in ("full","core"):
            projections[key,label,mode] = predict(name,others,*inputs[key,n],mode)


def score(key):
    name,r,h = key
    orig = measured[key]
    native, Q, T = orig["native"],orig["Q"],orig["raw_z"]
    assert native>0
    own = ratios[name][key]
    donors = [v[key] for d,v in ratios.items() if d!=name]
    np.testing.assert_allclose([t["neff"] for t in [own]+donors],vet[key]["neff"],rtol=1.e-10)
    np.testing.assert_allclose([t["sphere"] for t in donors],own["sphere"],rtol=1.e-10)
    assert len(donors)==7
    for field in ("br","bz","pr","pz","raw_r","raw_z","dr","dz"):
        np.testing.assert_allclose(orig[field],controls[key,512][field],rtol=1.e-13)
    alpha,pred = projections[key,"grid512","full"]
    ar = np.array([t["grid512"] for t in donors])
    br,bz,pr,pz = (orig[k] for k in ("br","bz","pr","pz"))
    proxy = orig["raw_r"]-br
    donor_predictions = bz+ar*proxy
    est = T-pred
    oracle = orig["raw_error"]
    ownerr = T-bz-own["grid512"]*proxy
    missing = (orig["alpha"]-alpha)*proxy
    np.testing.assert_allclose(est,oracle+missing,atol=1.e-9)
    np.testing.assert_allclose(np.median(donor_predictions),pred,atol=1.e-9)
    raw = dict(host=name,r=r,h=h,eligible=int(own["neff"]>=100),prior=int(orig["eligible"]),
               neff=own["neff"],alpha=alpha,native=native,T=T,Q=Q,pred=pred,
               pred_low=min(donor_predictions),pred_high=max(donor_predictions),
               negative_amp=int(proxy<0),nonpositive_r=sum(t["grid512_r"]<=0 for t in donors),
               signed=est/native,loss=abs(est)/native,q_loss=abs(T-Q)/native,
               oracle_loss=abs(oracle)/native,own_loss=abs(ownerr)/native,
               missing=abs(missing)/native,halo_spread=np.ptp(donor_predictions)/native,
               closer=int(abs(est)<abs(T-Q)),all_closer=int(max(abs(T-donor_predictions))<abs(T-Q)),
               outside=int(not min(donor_predictions)<=T<=max(donor_predictions)),
               width_q=int(min(donor_predictions)<=Q<=max(donor_predictions)))
    for mode,coef in (("full",alpha),("core",projections[key,"grid512","core"][0]),
                      ("sphere",own["sphere"]),("own",own["grid512"]),("oracle",orig["alpha"])):
        error = T-bz-coef*proxy
        gap = pz-coef*pr
        raw[mode+"_error"] = abs(error)/native
        raw[mode+"_gap"] = abs(gap)/native
        raw[mode+"_half"] = int(2*abs(error)<abs(gap))
        raw[mode+"_closer"] = int(abs(error)<abs(T-Q))
    raw["all_half"] = int(all(2*abs(T-donor_predictions)<abs(pz-ar*pr)))
    raw["gap_positive"] = int(pz>alpha*pr)
    raw["gap_all_positive"] = int(all(pz>ar*pr))
    raw["gap_cross"] = int(min(pz-ar*pr)<=0<=max(pz-ar*pr))
    # A positive combination of donors has a moment ratio inside their convex hull.
    assert all(t["grid512_r"]>0 for t in donors)
    raw["interval_half"] = int(raw["all_half"] and not raw["gap_cross"])
    # The margin is piecewise linear with at most two interior breakpoints.
    probes = [ar.min(),ar.max()]
    for numerator,denominator in [(T-bz,proxy),(pz,pr)]:
        if denominator and ar.min()<numerator/denominator<ar.max():
            probes.append(numerator/denominator)
    q = np.array(probes)
    margin = abs(pz-q*pr)-2*abs(T-bz-q*proxy)
    assert bool(raw["interval_half"])==bool(min(margin)>1.e-10)
    raw["interval_possible"] = int(max(margin)>0)
    # Signed error of the gravitational prediction if T_R were exact.
    raw["geometry"] = abs(orig["dz"]-alpha*orig["dr"])/native
    raw["true_r_loss"] = abs(T-bz-alpha*orig["dr"])/native
    detail = []
    for label,n in variants.items():
        if label in ("grid512","sphere"):
            continue
        ratio,y = projections[key,label,"full"]
        t = controls[key,n]
        detail.append(dict(host=name,h=h,r=r,variant=label,eligible=raw["eligible"],
                          alpha_shift=abs(ratio-alpha),prediction_shift=abs(y-pred)/native,
                          changed_half=int((2*abs(T-y)<abs(t["pz"]-ratio*t["pr"]))!=raw["full_half"]),
                          changed_closer=int((abs(T-y)<abs(T-t["Q"]))!=raw["closer"])))
    return raw,detail


rows,details = [],[]
for key in sorted(measured):
    a,b = score(key)
    rows.append(a)
    details.extend(b)
assert len(rows)==312 and len(details)==1248
write("predictions",rows)
write("accuracy",details)

hosts, stats = [], []
summed = ["negative_amp","nonpositive_r","closer","all_closer","outside","width_q","all_half",
          "gap_positive","gap_all_positive","gap_cross","interval_half","interval_possible"]
medians = ["signed","q_loss","missing","halo_spread","geometry","true_r_loss"]
for k in ("full","core","sphere","own","oracle"):
    summed.extend([k+"_half",k+"_closer"])
    medians.extend([k+"_error",k+"_gap"])
for cut in ("eligible","prior"):
    for h in (2.,3.,4.):
        pool = []
        for name in names:
            t = [x for x in rows if x["host"]==name and x["h"]==h and x[cut]]
            assert t
            item = dict(host=name,series="MHD+" if name in mhd else "Core",h=h,cut=cut,n=len(t))
            for k in summed:
                item[k] = sum(x[k] for x in t)
            for k in medians:
                item[k] = np.median([x[k] for x in t])
            hosts.append(item)
            pool.append(item)
        for series in ("all","Core","MHD+"):
            v = [x for x in pool if series=="all" or x["series"]==series]
            res = dict(series=series,h=h,cut=cut,n_host=len(v),n=sum(x["n"] for x in v))
            for k in summed:
                res[k] = sum(x[k] for x in v)
            for k in medians:
                res[k] = np.median([x[k] for x in v])
            res["majority"] = sum(2*x["full_half"]>x["n"] for x in v)
            res["majority_all"] = sum(2*x["all_half"]>x["n"] for x in v)
            stats.append(res)
write("hosts",hosts)
write("sample",stats)
for label in ("half_angles","half_nodes","grid256","grid384"):
    d = [x for x in details if x["eligible"] and x["h"]==3. and x["variant"]==label]
    print(label,len(d),max(t["prediction_shift"] for t in d),sum(t["changed_half"] for t in d),
          sum(t["changed_closer"] for t in d))

plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes = plt.subplots(1,2,figsize=(9.55,4.7),sharey=True,gridspec_kw={"wspace":0})
sample = [x for x in hosts if x["h"]==3. and x["cut"]=="eligible"]
styles = [[("oracle_error","Native halo","#6a6a6a","^"),
           ("full_error","Other haloes","#005691","o"),("q_loss","QUMOND","#c0540c","s")],
          [("oracle_half","Native halo","#6a6a6a","^"),
           ("full_half","Median of seven","#005691","o"),("all_half","All seven","#00835d","D")]]
for j,ax in enumerate(axes):
    ax.set_ylim(-.7,9.65)
    ax.set_yticks(range(8),[n+(" *" if n in mhd else "") for n in names[::-1]])
    ax.tick_params(top=True,right=True)
    ax.set_xlim(-.04,1.07 if j else 1.07*max(x[key] for key,*_ in styles[j] for x in sample))
    for k,(key,label,color,marker) in enumerate(styles[j]):
        for x in sample:
            y = 7-names.index(x["host"])+(1-k)*.24
            value = x[key]/x["n"] if j else x[key]
            ax.plot([0,value],[y,y],lw=1.1,color=color)
            ax.plot(value,y,marker=marker,ms=4.6,color=color)
    ax.legend(handles=[Line2D([],[],color=c,marker=m,ms=4.,lw=1.,label=lab) for k,lab,c,m in styles[j]],
              loc="upper right",handlelength=1.15,borderaxespad=.6,frameon=False)
    ax.set_xlabel(("Median absolute error / native vertical moment",
                   "Fraction with error below half the model difference")[j])
    ax.xaxis.set_major_locator(plt.MaxNLocator(5,prune=None if j else "upper"))
fig.subplots_adjust(left=.105,right=.99,bottom=.14,top=.98)
for ext in ["png","pdf"]:
    fig.savefig("dark."+ext,dpi=170)
print("CROSS_SCORE_VERIFIED")
