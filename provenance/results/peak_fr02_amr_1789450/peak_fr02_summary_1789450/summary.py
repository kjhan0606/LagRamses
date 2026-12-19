"""Compare measured NGC 2403 local contrasts with identical angular sampling."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(file):
    return json.loads(Path(file).read_text())


obs = read("errors.json")
sig = obs["sigma_dex"]
r = np.array([1.77, 2.18, 2.57])
u = np.log(r[1]/r[0])/np.log(r[2]/r[0])
w = np.array([u-1, 1, -u])
labels = ["L9", "L10", "L11", "L10near", "L10wide"]
edges = [4.5, 3.25, 3.125, 2.75, 4.0]
widths = [125., 62.5, 31.25, 62.5, 62.5]
comparison = {}
rows = []
for ml in (.5, .7):
    uniform, = [entry["gaps"] for entry in obs["models"] if entry["ml"] == ml]
    gaps, speeds, native = {}, {}, {}
    for label, width, edge in zip(labels, widths, edges, strict=True):
        base = Path(str(ml), label)
        record = read(base/"measurement.json")
        assert record["ml"] == ml and record["dx_pc"] == width
        np.testing.assert_array_equal(record["radii_kpc"], r)
        np.testing.assert_allclose(record["uniform_gap_dex"], uniform[str(width)]["gap"], atol=1e-13, rtol=0)
        solve = (base/"solve.log").read_text()
        if label in ("L10near", "L10wide"):
            assert float(solve.split("FINE_EDGE_KPC")[1].split()[0]) == edge
        leaf_count = int(solve.split("MESH")[1].split()[2])
        assert leaf_count == round((2*edge*1000/width)**2) * {"L9":20, "L11":32}.get(label, 20)
        for entry in record["measurements"]:
            speed = np.asarray(entry["kms"])
            c = np.log10(speed**2/r) @ w
            gap = c[1]-c[2]
            np.testing.assert_allclose(c, entry["contrast_dex"], atol=1e-13, rtol=0)
            np.testing.assert_allclose(gap, entry["gap_dex"], atol=1e-13, rtol=0)
            typ, count = entry["gradient"], entry["angles"]
            rows.append([ml, label, width, edge, typ, count, *c, gap, record["uniform_gap_dex"],
                         gap/sig["0.0"], *entry["max_offset_kms"]])
            gaps[label,typ,count] = gap
            if (typ,count) == ("native",64):
                native[label] = gap
                speeds[label] = speed
        assert len(record["measurements"]) == 4
    comparison[ml] = dict(
        native_gap_dex=native,
        last_change_dex=native["L11"]-native["L10"],
        last_max_speed_change_kms=abs(speeds["L11"]-speeds["L10"]).max(axis=1).tolist(),
        finest_minus_uniform_dex=native["L11"]-uniform["31.25"]["gap"],
        finest_max_speed_offset_kms=abs(speeds["L11"]-np.asarray(read(Path(str(ml),"L11/measurement.json"))["uniform_kms"])).max(axis=1).tolist(),
        finest_gap_over_sigma={k:native["L11"]/v for k,v in sig.items()},
        finest_gradient_change_dex=gaps["L11","fourth",64]-native["L11"],
        finest_sampling_change_dex=gaps["L11","native",1024]-native["L11"],
        edge_span_dex=float(np.ptp([native[k] for k in ("L10near","L10","L10wide")])),
        edge_max_speed_change_kms=np.ptp(np.stack([speeds[k] for k in ("L10near","L10","L10wide")]),axis=0).max(axis=1).tolist(),
        finest_contrast_dex=(np.log10(speeds["L11"]**2/r) @ w).tolist())
with open("contrast.csv","x") as stream:
    writer = csv.writer(stream,lineterminator="\n")
    writer.writerow(("ml mesh dx_pc edge_kpc gradient angles bar_dex q_dex nfw_dex gap_dex uniform_gap_dex "
                     "gap_over_independent_sigma max_db_kms max_dq_kms max_dh_kms").split())
    writer.writerows(rows)
with open("summary.json","x") as stream:
    json.dump(dict(observed_dex=obs["observed_dex"],sigma_dex=sig,comparison=comparison),stream,
              indent=2,allow_nan=False)
    stream.write("\n")

plt.rcParams.update({"font.size":10, "font.family":"DejaVu Sans","pdf.fonttype":42})
fig,(left,right)=plt.subplots(1,2,figsize=(8.1,3.7))
fig.subplots_adjust(left=.105,right=.985,bottom=.16,top=.976,wspace=.33)
left.set(xlim=(-.46,2.46),ylim=(-.004,.052),ylabel="Local contrast (dex)",
         xticks=[0,1,2],xticklabels=["Observed",r"$M/L=0.5$",r"$M/L=0.7$"])
left.text(.04,.96,"NGC 2403   |   2.18 kpc",va="top",transform=left.transAxes)
left.errorbar(0,obs["observed_dex"],yerr=sig["0.0"],fmt="o",color="#243b50",capsize=5)
for i,(name,marker,color) in enumerate([("QUMOND","o","#006c76"),("NFW","s","#b04a16")]):
    left.plot(np.array([1,2])+.15*(2*i-1),[comparison[m]["finest_contrast_dex"][i+1] for m in (.5,.7)],
              marker,ms=6,color=color,label=name)
left.legend(loc="lower right",frameon=False)
right.set(xlim=(-.25,2.25),ylim=(0,.00435),ylabel="QUMOND − NFW (dex)",
          xticks=[0,1,2],xticklabels=["125","62.5","31.25"],xlabel="Cell width (pc)")
right.text(.04,.96,"Effect of grid spacing",va="top",transform=right.transAxes)
for m,color in ((.5,"#42438a"),(.7,"#a34157")):
    y = [comparison[m]["native_gap_dex"][k] for k in labels[:3]]
    g, = [v["gaps"] for v in obs["models"] if v["ml"] == m]
    right.plot(range(3),y,"o-",ms=5,color=color,label=fr"AMR $M/L={m}$")
    right.plot(range(3),[g[str(dx)]["gap"] for dx in widths[:3]],"x--",color="#3a3a3a",
               label="Uniform" if m==.5 else None)
right.legend(loc="lower center",ncol=2,columnspacing=.7,handlelength=1.35,frameon=False)
for ax in (left,right):
    ax.tick_params(direction="in",top=True,right=True)
    ax.grid(axis="y",color=".89",lw=.55)
    ax.set_axisbelow(True)
fig.savefig("ngc2403_amr.pdf")
fig.savefig("ngc2403_amr.png",dpi=160)
