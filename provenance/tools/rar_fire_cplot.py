"""Forecast under two assumptions about the instrument noise."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

with open("test.csv") as f:
    table = list(csv.DictReader(f))
meta = json.loads(Path("forecast.json").read_text())
for mode, data in meta["covariance"].items():
    np.linalg.cholesky(data)
    np.testing.assert_allclose(np.sqrt(np.diag(data)), meta["ring_noise"][mode])
for row in table:
    for model in ("Q","halo"):
        right, high, low = [float(row[model+"_"+key]) for key in ("correct","strong_correct","strong_wrong")]
        assert 0 <= high <= right <= 1-low <= 1
    assert float(row["balanced"]) == .5*(float(row["Q_correct"])+float(row["halo_correct"]))

fig, axes = plt.subplots(1,3,figsize=(9,3.55),sharex=True,sharey=True,gridspec_kw=dict(wspace=0))
for ax, halo in zip(axes, ("NFW","m11i","m11e")):
    ax.axhline(50, color=".55",lw=.9,ls=":")
    for mode,color,symbol,desc in [("beam_independent_channels","#16648c","o","Independent"),
                                   ("autocorrelation_hanning","#ad431f","s","Correlated")]:
        for rings,ls in (("3","-"), ("2","--")):
            rows = [r for r in table if r["mode"]==mode and r["prior"]=="constant_sfr_broad"
                    and r["pressure"]=="1" and r["halo"]==halo and r["rings"]==rings]
            rows.sort(key=lambda r:float(r["noise_factor"]), reverse=True)
            np.testing.assert_array_equal([float(r["noise_factor"]) for r in rows],[1.,.5,.25])
            y = 100*np.array([float(r["balanced"]) for r in rows])
            assert y.min() >= 42
            ax.plot([0,1,2],y,ls=ls,marker=symbol,ms=4,color=color,mfc=color if rings=="3" else "white",
                    label=desc if rings=="3" else None, lw=1.3)
    ax.set(xticks=[0,1,2],xticklabels=["1","1/2","1/4"],yticks=np.arange(50,101,10),
           xlim=(-.25,2.3),ylim=(40,122))
    ax.text(.05,.95,halo,transform=ax.transAxes,fontsize=11,va="top")
    ax.tick_params(direction="in")
axes[0].set_ylabel("Correct decisions (%)",fontsize=11)
axes[0].legend(loc="upper right",fontsize=9,frameon=False,borderpad=.3)
axes[1].text(.95,.95,"Filled   All three\nOpen   Outer two",transform=axes[1].transAxes,
             fontsize=9,ha="right",va="top")
fig.supxlabel("Channel rms relative to the catalogue value",fontsize=11,y=.025)
fig.subplots_adjust(left=.082,bottom=.19,top=.98,right=.985)
for ext in ("png","pdf"):
    fig.savefig("forecast."+ext,dpi=155)

# A forced decision can be much easier than a high likelihood ratio.
fig, axes = plt.subplots(1,2,figsize=(7.4,3.55),sharey=True,sharex=True,gridspec_kw=dict(wspace=0))
for ax, label, truth in zip(axes, ("Q","halo"), ("QUMOND", "NFW")):
    rows = [r for r in table if r["mode"]=="autocorrelation_hanning" and r["halo"]=="NFW"
            and r["pressure"]=="1" and r["prior"]=="constant_sfr_broad" and r["rings"]=="3"]
    rows.sort(key=lambda r:float(r["noise_factor"]),reverse=True)
    x = np.arange(3)
    right, strong, wrong = np.array([[100*float(r[label+"_"+k]) for r in rows]
                                    for k in ("correct","strong_correct","strong_wrong")])
    bars = ax.bar(x-.17,right,.31,color="#91bbc9",label="Forced choice")
    strongbars = ax.bar(x+.17,strong,.31,color="#1a526c",label="Odds ≥ 10")
    for handles in (bars, strongbars):
        ax.bar_label(handles,fmt="%.1f",padding=2,fontsize=9)
    ax.set(xticks=x,xticklabels=["1","1/2","1/4"],yticks=np.arange(0,101,20),
           xlim=(-.62,2.62),ylim=(0,130))
    ax.text(.05,.95,"Input "+truth,transform=ax.transAxes,fontsize=11,va="top")
    ax.tick_params(direction="in")
axes[0].set_ylabel("Correct decisions (%)",fontsize=11)
axes[1].legend(loc="upper right",frameon=False,fontsize=9,handlelength=1.,borderpad=.4)
fig.supxlabel("Channel rms relative to the catalogue value",fontsize=11,y=.02)
fig.subplots_adjust(left=.10,bottom=.195,top=.98,right=.99)
for ext in ("png","pdf"):
    fig.savefig("decisions."+ext,dpi=155)
