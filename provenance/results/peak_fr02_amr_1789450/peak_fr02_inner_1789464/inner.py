"""Inner NGC 2403 rotation curve and observed minus predicted log acceleration."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RegularGridInterpolator

observed = np.genfromtxt("observed.csv", names=True, delimiter=",")
obs = observed[observed["radius_kpc"] <= 2.57]
r, v, e = [obs[k] for k in ("radius_kpc", "vobs", "vobs_err")]
assert len(r)==16 and r[0]==1.06 and r[-1]==2.57 and np.all(np.diff(r)>0)
assert (v>0).all() and (e>0).all()
uniform = np.genfromtxt("uniform.csv", names=True, delimiter=",")
length, time = np.loadtxt("source.txt")[:2]
kpc = 3.0856775814913673e21
angle = np.arange(64)*2*np.pi/64
directions = np.column_stack((np.cos(angle), np.sin(angle)))
triplet = np.searchsorted(r, [1.77, 2.18, 2.57])
rows = []
summary = {}
plt.rcParams.update({"font.size":10,"font.family":"DejaVu Sans","pdf.fonttype":42})
fig,axes = plt.subplots(2,2,figsize=(8,5.9),sharex=True,sharey="row",height_ratios=[1.25,1])
fig.subplots_adjust(left=.102,right=.98,bottom=.10,top=.975,wspace=0,hspace=0)
for col, ml in enumerate((.5,.7)):
    curves = {}
    for label in ("L9","L10","L11","L10near","L10wide"):
        directory = Path(str(ml),label)
        record = json.loads((directory/"measurement.json").read_text())
        width = record["dx_pc"]
        ref = uniform[(uniform["ml"]==ml)&(uniform["dx_pc"]==width)&(uniform["radius_kpc"]<=2.57)]
        np.testing.assert_array_equal(ref["radius_kpc"],r)
        base = np.column_stack([ref[k] for k in ("baryon_kms","qumond_kms","nfw_kms")])
        if label=="L11":
            fine_reference=base.copy()
        halo2 = base[:,2]**2-base[:,0]**2
        assert (halo2>0).all()
        plane = np.loadtxt(directory/"plane.txt")
        x,y,z = [np.unique(plane[:,i]) for i in range(3)]
        assert len(z)==2 and len(plane)==len(x)*len(y)*2
        grad = plane[np.lexsort((plane[:,2],plane[:,1],plane[:,0])),3:7]
        grad = grad.reshape(len(x),len(y),2,2,2).mean(axis=2)
        sample = RegularGridInterpolator((x*length/kpc,y*length/kpc),grad)
        radial = np.einsum("raij,aj->rai",sample(r[:,None,None]*directions),directions)
        assert np.all(radial>0)
        bar, q = np.sqrt(np.median(radial,axis=1).T * (length/time**2) * r*kpc)/1e5
        halo = np.sqrt(bar**2+halo2)
        curves[label] = np.column_stack((bar,q,halo))
        prev, = [p for p in record["measurements"] if p["gradient"]=="native" and p["angles"]==64]
        np.testing.assert_allclose(curves[label][triplet].T,prev["kms"],rtol=1e-12,atol=0)
        for i in range(len(r)):
            rows.append([ml,label,width,r[i],v[i],e[i],*curves[label][i],*base[i],
                         *list((curves[label][i]*1e3)**2/(r[i]*kpc/100)),
                         *list(2*np.log10(v[i]/curves[label][i]))])
    fine = curves["L11"]
    delta = fine-v[:,None]
    summary[ml] = dict(
        first_kms=fine[0].tolist(), observed_first_kms=[v[0],e[0]],
        rms_kms=np.sqrt((delta**2).mean(axis=0)).tolist(),
        mean_prediction_minus_observed_kms=delta.mean(axis=0).tolist(),
        max_offset_uniform_kms=abs(fine-fine_reference).max(axis=0).tolist(),
        first_change_kms=(fine-curves["L10"])[0].tolist(),
        max_change_kms=abs(fine-curves["L10"]).max(axis=0).tolist(),
        max_boundary_span_kms=np.ptp([curves[k] for k in ("L10near","L10","L10wide")],axis=0).max(axis=0).tolist())
    top,bot=axes[:,col]
    top.set(xlim=(.99,2.66),ylim=(48,129))
    top.text(.05,.94,fr"NGC 2403    $M/L={ml}$",transform=top.transAxes,va="top")
    top.errorbar(r,v,yerr=e,fmt="o",ms=3,color="#192936",lw=1,label="SPARC",zorder=4)
    top.plot(r,fine[:,0],":",lw=1.7,color="#667782",label="Baryons")
    bot.axhline(0,color=".55",lw=.85)
    for j,name,color,ls in ((1,"QUMOND","#006d75","-"),(2,"Baryons + NFW","#b14b18","--")):
        top.plot(r,fine[:,j],ls,color=color,lw=1.6,label=name)
        bot.errorbar(r,2*np.log10(v/fine[:,j]),yerr=2*e/v/np.log(10),fmt=ls,lw=1.4,
                     elinewidth=.8,color=color)
    bot.set(ylim=(-.18,.24),xlabel=r"$R$ (kpc)",xticks=[1.2,1.5,1.8,2.1,2.4])
    bot.text(.05,.93,"Observed − model",transform=bot.transAxes,va="top")
    for ax in (top,bot):
        ax.tick_params(direction="in",top=True,right=True)
        ax.grid(color=".92",lw=.5)
        ax.set_axisbelow(True)
axes[0,0].set_ylabel(r"$V$ (km s$^{-1}$)")
axes[1,0].set_ylabel(r"$\Delta\log_{10}g$ (dex)")
axes[0,0].legend(loc="upper left",bbox_to_anchor=(.02,.86),frameon=False,fontsize=10,ncol=2,
                 handlelength=1.45,columnspacing=.65,handletextpad=.4)
fig.savefig("inner.pdf")
fig.savefig("inner.png",dpi=155)
with open("inner.json","x") as f:
    json.dump(summary,f,indent=2,allow_nan=False)
    f.write("\n")
with open("inner.csv","x") as f:
    writer = csv.writer(f,lineterminator="\n")
    writer.writerow(("ml mesh dx_pc radius_kpc observed_kms err_kms bar_kms q_kms nfw_kms "
                     "uniform_bar_kms uniform_q_kms uniform_nfw_kms bar_ms2 q_ms2 nfw_ms2 "
                     "residual_bar_dex residual_q_dex residual_nfw_dex").split())
    writer.writerows(rows)
