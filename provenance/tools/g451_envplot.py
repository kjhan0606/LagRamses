"""Compare baryonic environments at the same stages without pooling the two clocks."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullFormatter
import numpy as np
from scipy.stats import rankdata
from zoom_paired_ages import elapsed_myr, read_info

with open("fields.csv") as f:
    data = list(csv.DictReader(f))
with open("paired.csv") as f:
    pairs = list(csv.DictReader(f))
for row in data:
    for k in row.keys()-{"model","source","site","stage"}:
        row[k] = float(row[k])
    np.testing.assert_allclose(np.linalg.norm([row[k] for k in ("gx","gy","gz")]), row["strength"],rtol=1.e-12)
    np.testing.assert_allclose(row["C_ext"]+row["C_int"], row["C_full"],atol=1.e-12,rtol=0.)
sites = ["434","451","470","487","503","1059"]
stages = ["epoch","resume","extend"]
all_stages = stages+["step621"]
d = {(r["stage"],r["model"],r["source"],r["site"],r["cut_cells"]):r for r in data}
assert len(d)==len(data)==210
paired = {(r["stage"],r["site"],int(r["cut_cells"])):r for r in pairs}
assert len(paired)==len(pairs)==63
times = {}
for stage in all_stages:
    for model in ("l","q"):
        p = Path(stage+"_"+model+".txt")
        if stage=="step621" and model=="l":
            assert not p.exists()
            continue
        h = read_info(p)
        np.testing.assert_allclose(1/h["aexp"]-1, d[stage,model,"gas","451",8]["z"],rtol=1.e-11)
        times[stage,model] = elapsed_myr(h["aexp"],h["H0"],h["omega_m"],h["omega_l"],h["omega_k"])


def vector(row):
    return np.array([row[k] for k in ("gx","gy","gz")])


def angle(a,b):
    return np.degrees(np.arccos(np.clip(a@b/(np.linalg.norm(a)*np.linalg.norm(b)),-1,1)))


def write(name,rows):
    with open(name,"x",newline="") as f:
        w = csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


rankings, histories = [], []
for cut in (4,8,16):
    for stage in stages:
        def strengths(model,source):
            return np.array([d[stage,model,source,site,cut]["strength"] for site in sites])
        l, q, total = strengths("l","gas"),strengths("q","gas"),strengths("l","total")
        assert all(len(set(v))==6 for v in (l,q,total))
        angles = [angle(vector(d[stage,"l","gas",s,cut]),vector(d[stage,"q","gas",s,cut])) for s in sites]
        np.testing.assert_allclose(angles,[float(paired[stage,s,cut]["gas_angle_deg"]) for s in sites],atol=1.e-9)
        select = lambda v: [sites[i] for i in np.argsort(v)[::-1]]
        rankings.append(dict(stage=stage,cut_cells=cut,
            l_order=" ".join(select(l)),q_order=" ".join(select(q)),lcdm_total_order=" ".join(select(total)),
            rank_correlation=np.corrcoef(rankdata(l),rankdata(q))[0,1],
            strongest_three_shared=len(set(select(l)[:3])&set(select(q)[:3])),
            median_gas_angle_deg=float(np.median(angles)),max_gas_angle_deg=max(angles)))
    for site in sites+["q_parent"]:
        for model,source in (("l","gas"),("l","total"),("q","gas")):
            prev = None
            for stage in (stages if model=="l" else all_stages):
                row = d[stage,model,source,site,cut]
                rate,turn,dt = None,None,None
                if prev is not None:
                    dt = times[stage,model]-times[prev["stage"],model]
                    assert dt>0
                    rate = np.log(row["strength"]/prev["strength"])/dt
                    turn = angle(vector(row),vector(prev))
                histories.append(dict(stage=stage,z=row["z"],t_myr=times[stage,model],
                    site=site,model=model,source=source,cut_cells=cut,cut_kpc=row["cut_kpc"],
                    acceleration_a0=row["strength"],rms_over_mean=row["rms_ext_over_mean"],
                    rms_over_internal=row["rms_ext_over_int"],dt_myr=dt,delta_ln_g_per_myr=rate,
                    change_direction_deg=turn))
                prev = row
write("ranks.csv",rankings)
write("history.csv",histories)
checks = json.loads(Path("checks.json").read_text())["checks"]
assert len(checks)==30
print("max difference",max(r["max_absolute_a0"] for r in checks))
print("max residual",max(max(r["full_residual"],r["masked_residual"]) for r in checks))

plt.rcParams.update({"font.size":10,"legend.fontsize":10,"axes.linewidth":.8,
                      "xtick.direction":"in","ytick.direction":"in","pdf.fonttype":42,
                      "axes.edgecolor":"#243750","axes.labelcolor":"#243750"})
fig = plt.figure(figsize=(9.35,4.85))
grid = fig.add_gridspec(2,2,left=.094,bottom=.14,right=.984,top=.98,wspace=.31,hspace=0,width_ratios=(1.,1.25))
a = fig.add_subplot(grid[:,0])
b = fig.add_subplot(grid[0,1])
c = fig.add_subplot(grid[1,1],sharex=b)
palette = [("l","gas","#225e9b","o",r"$\Lambda$CDM gas"),
           ("l","total","#21816b","^",r"$\Lambda$CDM gas + CDM"),
           ("q","gas","#c54921","s","QUMOND gas")]
def bounds(ax, values, lower=.15, upper=.24):
    lo,hi = np.log10([min(values),max(values)])
    span = max(hi-lo,.4)
    ax.set_ylim(10**(lo-lower*span),10**(hi+upper*span))
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=7))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.grid(axis="y",lw=.6,color="#d6e1eb")
    ax.set_axisbelow(True)

lines, strengths, scatter = [],[],[]
labels = sites+["q_parent"]
for j,(model,source,color,marker,label) in enumerate(palette):
    path = [d[st,model,source,"451",8] for st in (stages if model=="l" else all_stages)]
    z = [r["z"] for r in path]
    y = [r["strength"] for r in path]
    a.plot(z,y,marker=marker,color=color,ls="--" if source=="total" else "-",lw=1.5,ms=5,label=label)
    lines.extend(y)
    for ax,k,store in ((b,"strength",strengths),(c,"rms_ext_over_mean",scatter)):
        vals = [d["extend",model,source,site,8][k] for site in labels]
        store.extend(vals)
        ax.scatter(np.arange(7)+.21*(j-1),vals,color=color,marker=marker,s=26,zorder=4)
bounds(a, lines, lower=.13, upper=.72)
bounds(b, strengths, lower=.11, upper=.40)
bounds(c, scatter, lower=.12, upper=.43)
# Keep decades away from the common edge of the two right panels.
b.set_ylim(7.e-6, 9.)
c.set_ylim(9.e-3, 65.)
a.set(xlim=(87,46), xticks=[85,75,65,55,50],xlabel="Redshift", ylabel=r"External Newtonian acceleration  ($a_0$)")
a.text(.055,.95,"a   G451",transform=a.transAxes,va="top",weight="bold")
a.legend(loc="upper left",frameon=False,bbox_to_anchor=(.018,.875),handlelength=1.8)
b.text(.045,.92,r"b   External field at $z=58.83$",weight="bold",transform=b.transAxes,va="top")
b.set(ylabel=r"$|\langle\mathbf{g}_{\rm ext}\rangle|/a_0$",xlim=(-.53,6.53))
b.tick_params(labelbottom=False)
c.text(.045,.92,"c   Variation across the aperture",weight="bold",transform=c.transAxes,va="top")
c.set(ylabel="RMS / mean field",xticks=np.arange(7),xticklabels=sites+["Q peak"],xlabel="Comoving site")
fig.savefig("environment.png",dpi=180)
fig.savefig("environment.pdf")
