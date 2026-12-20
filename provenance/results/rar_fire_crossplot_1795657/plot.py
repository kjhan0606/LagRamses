"""Verify field averages and plot strong preference for QUMOND in halo mocks."""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

with open("cross.csv") as f:
    data = list(csv.DictReader(f))
with open("summary.csv") as f:
    summary = list(csv.DictReader(f))
models = ("Q", "NFW", "m11i", "m11e")
tests = ("NFW", "m11i", "m11e", "FIRE_pair", "all_three")
fields = {r["field"] for r in data}
assert len(fields) == 3 and len(data) == 120 and len(summary) == 10
plt.rcParams.update({"font.size": 10, "pdf.fonttype": 42})
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.05), sharex=True, sharey=True)
for ax, rings in zip(axes, ("3", "2")):
    p = np.empty((len(tests), 3))
    for i, test in enumerate(tests):
        ref, = [s for s in summary if s["rings"] == rings and s["comparator"] == test]
        correct = []
        for j, model in enumerate(models):
            group = [r for r in data if r["rings"] == rings and r["comparator"] == test and r["truth"] == model]
            assert len(group) == 3 and {r["field"] for r in group} == fields
            scores = {}
            for metric in ("Q", "strong_Q", "strong_halo"):
                v = np.array([float(r[metric]) for r in group])
                np.testing.assert_array_equal(v*1024, np.round(v*1024))
                assert np.all((v>=0)&(v<=1))
                scores[metric] = v.mean()
                np.testing.assert_allclose(scores[metric], float(ref[model+"_"+metric]), atol=1e-12, rtol=0)
            assert scores["strong_Q"] <= scores["Q"] <= 1-scores["strong_halo"]
            correct.append(scores["Q"] if not j else 1-scores["Q"])
            if j:
                p[i,j-1] = scores["strong_Q"]*100
        np.testing.assert_allclose((correct[0]+np.mean(correct[1:]))/2, float(ref["balanced"]))
    ax.imshow(p, aspect="auto", cmap="Blues", vmin=0, vmax=70)
    ax.set_ylim(4.5,-1.45)
    ax.text(1,-.96,"Three annuli" if rings=="3" else "Outer two annuli", ha="center", va="center")
    ax.set_xticks(range(3),models[1:])
    ax.set_yticks(range(5),["NFW","m11i","m11e","Both FIRE","All three"])
    for (i,j), rate in np.ndenumerate(p):
        ax.text(j,i,f"{rate:.1f}%",ha="center",va="center",color="white" if rate>=40 else "#132535")
    ax.tick_params(length=0,pad=4)
axes[0].set_ylabel("Halo comparator")
fig.supxlabel("Halo used to generate the mock signal", fontsize=10, x=.565, y=.035)
fig.subplots_adjust(left=.15,right=.985,top=.97,bottom=.205,wspace=0)
fig.savefig("confusion.pdf")
fig.savefig("confusion.png",dpi=150)
