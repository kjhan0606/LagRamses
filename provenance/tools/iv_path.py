"""Test time resolution and compare velocity changes to the accumulated radial force."""
import csv
import json
from pathlib import Path
import sys
import matplotlib.pyplot as plt
import numpy as np

import iv_history as history

VEL = {"vr_kms":"mean_vr_kms","vphi_kms":"vphi_kms","vz_kms":"mean_vz_kms"}
TAGS = ("fast","slow","weak")
SEC_MYR = 365.25*86400*1.e6


def read_json(path):
    return json.loads(Path(path).read_text())


def records(path, steps):
    a = np.genfromtxt(path/"rings.csv",delimiter=",",names=True).reshape(steps+1,7)
    w = np.genfromtxt(path/"work.csv",delimiter=",",names=True)
    assert w.size==steps+1
    for arr in a,w:
        for key in arr.dtype.names:
            assert np.isfinite(arr[key]).all()
        np.testing.assert_allclose(arr["time_myr"],arr["step"]*.05,rtol=1.e-12)
    np.testing.assert_array_equal(w["step"],np.arange(steps+1))
    for j in range(7):
        for col in ("step","time_myr","external_a0"):
            np.testing.assert_array_equal(a[col][:,j],w[col])
    budget = read_json(path/"work.json")
    for k in w.dtype.names:
        np.testing.assert_allclose(w[k][-1],budget[k],rtol=1.e-12)
    for k,file in ((0,"initial.csv"),(-1,"final.csv")):
        tab = history.table(path/file)
        np.testing.assert_array_equal(a["radius_kpc"][k],tab["radius_kpc"])
        for key,ref in VEL.items():
            np.testing.assert_allclose(a[key][k],tab[ref],rtol=1.e-9,atol=1.e-8)
    return a,w


def profiles(path):
    with Path(path).open() as f:
        rows = [r for r in csv.DictReader(f) if r["comparison"]=="slow_minus_fast"]
    assert len(rows)==7
    return {name:np.array([float(row[name]) for row in rows]) for name in rows[0] if name!="comparison"}


def analyse():
    history.compare("ramp",400)
    fine, coarse = profiles("profiles.csv"),profiles("reference/profiles.csv")
    np.testing.assert_array_equal(fine["radius_kpc"],coarse["radius_kpc"])
    metrics = {}
    for k in (*VEL.values(),"total_layer","gravity_layer","rotation_layer","gas_mass_code","pressure_over_density_kms2"):
        a,b = coarse[k],fine[k]
        diff = b-a
        scale = np.linalg.norm(b)
        metrics[k] = dict(outer_200=float(np.mean(a[-3:])),outer_400=float(np.mean(b[-3:])),
                          max_abs_change=float(np.max(abs(diff))),
                          relative_l2_change=float(np.linalg.norm(diff)/scale) if scale>0 else None)
    pair = "slow_minus_fast"
    d200,d400 = [read_json(f)["contrasts"][pair]["D_dex"] for f in ("reference/summary.json","summary.json")]
    data = {k:records(Path("source")/k,400) for k in TAGS}
    fast,slow,weak = [data[k][0] for k in TAGS]
    time = slow["time_myr"][:,0]
    # Equal forcing until 8 Myr supplies a null comparison between two nodes.
    for col in (*VEL,"inward_ms2","gas_mass_code"):
        atol = {"inward_ms2":1.e-20,"gas_mass_code":1.e-14}.get(col,1.e-8)
        np.testing.assert_allclose(fast[col][:161],weak[col][:161],rtol=1.e-9,atol=atol)
        np.testing.assert_allclose(slow[col][0],weak[col][0],rtol=1.e-9,atol=atol)
    np.testing.assert_allclose(slow["external_a0"][200:],fast["external_a0"][200:],rtol=1.e-12)
    # Fixed Eulerian annuli do not follow gas parcels. This integral omits
    # pressure, angular momentum transport and changes of the weights.
    dg = fast["inward_ms2"]-slow["inward_ms2"]
    impulse = np.vstack([np.zeros(7),np.cumsum(.5*(dg[1:]+dg[:-1])*np.diff(time)[:,None]*SEC_MYR/1000.,axis=0)])
    velocity = {k:slow[k]-fast[k] for k in VEL}
    for k,col in VEL.items():
        np.testing.assert_allclose(velocity[k][-1],fine[col],rtol=1.e-9,atol=1.e-8)
    def outer(v):
        return v[:,-3:].mean(1)
    columns = dict(time_myr=time,fast_a0=fast["external_a0"][:,0],slow_a0=slow["external_a0"][:,0],
                   outward_acceleration_ms2=outer(dg),integrated_kms=outer(impulse),
                   **{k:outer(v) for k,v in velocity.items()})
    columns["vr_minus_integral_kms"] = columns["vr_kms"]-columns["integrated_kms"]
    np.savetxt("outer.csv",np.column_stack(list(columns.values())),delimiter=",",header=",".join(columns),comments="")
    budgets = {k:read_json(Path("source")/k/"work.json") for k in TAGS}
    contrast = {k:budgets["slow"][k]-budgets["fast"][k] for k in (
        "dE_E0","residual_momentum_E0","residual_density_E0","dL_L0","residual_L0")}
    summary = dict(slow_minus_fast=metrics,D200=d200,D400=d400,budgets=budgets,
                   differential_budget=contrast,
                   outer_at_myr={t:{k:float(x[20*t]) for k,x in columns.items()} for t in (8,10,15,20)})
    Path("convergence.json").write_text(json.dumps(summary,allow_nan=False,indent=2)+"\n")
    draw(columns)


def draw(c):
    plt.rcParams.update({"font.size":10,"xtick.direction":"in","ytick.direction":"in"})
    fig,axes=plt.subplots(3,1,sharex=True,figsize=(6.1,6.65),gridspec_kw={"hspace":0})
    t=c["time_myr"]
    labels = [("a   Imposed field",r"$g_\mathrm{ext}/a_0$"),
              ("b   Slow minus fast",r"$\Delta g_R$ ($10^{-12}$ m s$^{-2}$)"),
              ("c   Outer three rings",r"km s$^{-1}$")]
    for ax,(title,unit) in zip(axes,labels):
        ax.axvspan(10,20,color="#ebf1f4",zorder=-2)
        ax.axhline(0,color=".75",lw=.7,zorder=-1)
        ax.set_xlim(0,20)
        ax.tick_params(top=True,right=True)
        ax.text(.025,.93,title,transform=ax.transAxes,va="top",weight="bold")
        ax.set_ylabel(unit)
    axes[0].plot(t,c["slow_a0"],color="#b34018",label="Slow")
    axes[0].plot(t,c["fast_a0"],color="#185785",ls="--",label="Fast")
    axes[1].plot(t,c["outward_acceleration_ms2"]*1.e12,color="#245e79")
    axes[2].plot(t,c["vr_kms"],color="#185785",label=r"$\Delta v_R$")
    axes[2].plot(t,c["integrated_kms"],color="#b34018",ls="--",label=r"$\int \Delta g_R\,dt$")
    axes[2].plot(t,c["vphi_kms"],color="#16735a",ls="-.",label=r"$\Delta v_\phi$")
    for ax in axes:
        lo,hi=ax.get_ylim()
        ax.set_ylim(lo-.06*(hi-lo),hi+.45*(hi-lo))
    for ax in (axes[0],axes[2]):
        ax.legend(loc="upper right",frameon=False,ncol=3,columnspacing=.75,handletextpad=.4,handlelength=1.6)
    axes[2].set_xlabel("Time (Myr)")
    for ext in ("pdf","png"):
        fig.savefig("evolution."+ext,dpi=180,bbox_inches="tight")


if __name__=="__main__":
    if sys.argv[1]=="check":
        records(Path("trial"),1)
        history.compare("ramp",200)
    else:
        assert sys.argv[1]=="compare"
        analyse()
