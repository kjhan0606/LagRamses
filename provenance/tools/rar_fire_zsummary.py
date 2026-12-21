"""Summarize host medians, verify matched radial forces and compare gas axes."""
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
heights = [.5,1.,2.]
models = ["matched","sphere","native"]
# Use radial and off-plane components to recompute the comparisons independently.
records, sample, pairs = [], [], []
for j, host in enumerate(names):
    a, b = [read(f"{k}{j}.csv") for k in ("rings","planes")]
    assert len(a)==78 and len(b)==234 and all(a["host"]==host) and all(b["host"]==host)
    assert len(set(zip(b["s"], b["z"], b["cut"], b["n"])))==234
    np.testing.assert_allclose(b["d"]*b["scale"], b["p"], rtol=1.e-12, atol=0)
    np.testing.assert_allclose(b["s"]**2,b["z"]**2+b["R"]**2,atol=1.e-12)
    for x in a:
        v = b[(b["cut"]==x["cut"]) & (b["s"]==x["s"]) & (b["z"]==x["z"])]
        np.testing.assert_array_equal(v["n"],[256,384,512])
        mat = np.array([v["kb"]+v["kp"],v["kb"]+v["kd"]/v["d"]*v["p"],
                        v["kb"]+v["z"]*v["p"]/v["s"],v["kb"]+v["kd"]])
        assert bool(x["positive"]) == bool(mat.min()>0 and min(v["p"])>0 and min(v["d"])>0)
        if x["positive"]:
            err = np.max(abs((mat[:,1:] - mat[:,0:1])/mat[:,0:1]))
            assert bool(x["eligible"]) == bool(err<.05 and x["radial"])
            for k, y in zip(models, mat[1:]):
                gap = np.log10(mat[0])-np.log10(y)
                assert abs(gap[-1]-x["gap_"+k]) < 1.e-12
                assert bool(x["stable_"+k]) == bool(all(gap>0) or all(gap<0))
        else:
            assert not x["eligible"]
    for z in heights:
        both = []
        for cut in (10,5):
            r = a[(a["z"]==z)&(a["cut"]==cut)]
            assert len(r)==13
            eligible = r[r["eligible"]==1]
            both.append(eligible)
            rec = dict(host=host,series="MHD+" if host in mhd else "Core",z=z,cut=cut,tilt=r["tilt"][0],
                       radial=sum(r["radial"]),positive=sum(r["positive"]),n=len(eligible),stars=sum(r["traced"]),
                       max_neff=max(eligible["nstar"],default=0))
            for key in models:
                diff = eligible["gap_"+key]
                rec[key] = np.median(diff) if len(diff) else None
                rec[key+"_lo"] = min(diff,default=None)
                rec[key+"_hi"] = max(diff,default=None)
                rec[key+"_pos"] = sum(diff>0)
                rec[key+"_same"] = sum(eligible["stable_"+key])
                rec[key+"_span"] = max(eligible["spread_"+key],default=None)
            records.append(rec)
        common,i,k = np.intersect1d(*[v["s"] for v in both], return_indices=True)
        x,y = both[0]["gap_matched"][i],both[1]["gap_matched"][k]
        pairs.append(dict(host=host,z=z,tilt=rec["tilt"],n=len(common),
                          primary=np.median(x) if len(x) else None, alternate=np.median(y) if len(y) else None,
                          opposite=sum(x*y<0), max_shift=max(abs(x-y),default=None)))
        if z==1.:
            for row in both[0]:
                print(host, row["s"], row["gap_matched"], row["nstar"])

for z in heights:
    for cut in (10,5):
        for label in ("all","Core","MHD+"):
            sub = [r for r in records if r["cut"]==cut and r["z"]==z and (label=="all" or r["series"]==label)]
            result = dict(z=z,cut=cut,series=label,hosts=sum(r["n"]>0 for r in sub))
            for col in ("radial","positive","n","stars"):
                result[col] = sum(r[col] for r in sub)
            for key in models:
                vals = [r[key] for r in sub if r["n"]]
                result[key] = np.median(vals) if vals else None
                result[key+"_hosts_pos"] = sum(v>0 for v in vals)
                for col in ("_pos","_same"):
                    result[key+col] = sum(r[key+col] for r in sub)
            sample.append(result)
write("hosts",records)
write("sample",sample)
write("paired",pairs)

plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig, ax = plt.subplots(1,3,figsize=(9.45,4.8),sharex=True,sharey=True,gridspec_kw={"wspace":0})
styles = [("matched", "#115D91","o",.22,"Matched FIRE-2"),
          ("sphere", "#C05015","s",0.,"Matched sphere"),
          ("native", "#68616C","^",-.22,"Native FIRE-2")]
active = [r for r in records if r["cut"]==10 and r["n"]]
bound = max(abs(r[key+suffix]) for r in active for key in models for suffix in ("_lo","_hi"))
for a,z in zip(ax,heights):
    a.axvline(0.,color=".7",lw=.8,ymax=.82)
    a.set_ylim(-.6,9.45)
    a.set_xlim(-bound*1.08,bound*1.08)
    a.set_yticks(range(8),[n+(" *" if n in mhd else "") for n in names[::-1]])
    a.tick_params(top=True,right=True)
    a.text(.05,.95,f"$|z| = {z:g}$ kpc",va="top",transform=a.transAxes)
    for key,color,marker,offset,label in styles:
        for row in active:
            if row["z"]!=z:
                continue
            y = 7-names.index(row["host"])+offset
            a.plot([row[key+"_lo"],row[key+"_hi"]],[y,y],color=color,lw=1.)
            a.plot(row[key],y,color=color,marker=marker,ms=4.,ls="none")
    key,color,marker,offset,label = styles[heights.index(z)]
    a.legend(handles=[Line2D([],[],color=color,marker=marker,ls="-",lw=1.,ms=4.,label=label)],
             loc="upper left",bbox_to_anchor=(.018,.91),borderaxespad=0,frameon=False)
ax[1].set_xlabel(r"$\log_{10}(K_{\rm QUMOND}/K_{\rm model})$  (dex)")
fig.subplots_adjust(left=.1,right=.993,bottom=.13,top=.98)
for ext in ["pdf","png"]:
    fig.savefig("vertical."+ext,dpi=170)
print("ZSUMMARY_VERIFIED")
