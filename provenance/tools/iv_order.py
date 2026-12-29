"""Test equal exposure at fixed density and in live gas at two time resolutions."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
import matplotlib.pyplot as plt
from iv_history import table, read
from iv_path import records, SEC_MYR, VEL


def save_result(obj):
    Path("result.json").write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")


def finish(fig, basename):
    for fmt in ["pdf","png"]:
        fig.savefig(basename+"."+fmt,dpi=180,bbox_inches="tight")
    plt.close(fig)


def frozen():
    with open("reference/impulses.csv") as f:
        rows = list(csv.DictReader(f))
    stats = json.loads(Path("reference/summary.json").read_text())
    with open("live/profiles.csv") as f:
        live = [r for r in csv.DictReader(f) if r["comparison"]=="slow_minus_fast"]
    fig,axs=plt.subplots(3,1,figsize=(5.6,6.6),sharex=True,gridspec_kw={"hspace":0})
    labels = (("mean_vr_kms",r"a   $\Delta v_R$"),("mean_vz_kms",r"b   $\Delta v_z$"),
              ("vphi_kms",r"c   $\Delta v_\phi$"))
    out = {}
    for ax,(key,title) in zip(axs,labels):
        selected = [r for r in rows if r["quantity"]==key and r["comparison"]=="slow_minus_fast"]
        dat = lambda k:np.array([float(r[k]) for r in selected])
        r,x,y = dat("radius_kpc"),dat("impulse200"),dat("live200")
        assert len(r)==len(live)==7
        np.testing.assert_array_equal(r,[float(a["radius_kpc"]) for a in live])
        np.testing.assert_array_equal(y,[float(a[key]) for a in live])
        np.testing.assert_allclose(y-x,dat("live_minus_impulse"),atol=1.e-14)
        np.testing.assert_allclose(y[-3:].mean(),stats["slow_minus_fast"][key]["outer3_live200"],atol=1.e-14)
        out[key] = dict(fixed=x[-3:].mean(),live=y[-3:].mean(),excess=(y-x)[-3:].mean())
        ax.axvspan((r[3]+r[4])/2,r[-1]+.17,color="#ebf2f6",zorder=-5)
        ax.axhline(0,color=".72",lw=.7,zorder=-1)
        ax.plot(r,y,"-o",color="#195a86",label="Live gas",ms=4.8)
        ax.plot(r,x,"--s",color="#bf4513",label="Fixed density",ms=5,mfc="none",mew=1.2)
        ax.text(.035,.91,title,transform=ax.transAxes,va="top",weight="bold")
        lo,hi=ax.get_ylim()
        ax.set_ylim(lo-.09*(hi-lo),hi+.51*(hi-lo))
        ax.set_ylabel(r"km s$^{-1}$")
        ax.set_xlim(r[0]-.17,r[-1]+.17)
        ax.tick_params(top=True,right=True)
    axs[0].legend(loc="upper right",ncol=2,frameon=False,handlelength=2,columnspacing=1.)
    axs[2].set_xlabel("Radius (kpc)")
    save_result(out)
    finish(fig,"impulse")


def measure(steps):
    root=Path("source")
    initial=table(root/"slow"/"initial.csv")
    tags=("cycle","slow")
    results={}
    curves={}
    fields={}
    for tag in tags:
        path=root/tag
        report=json.loads((path/"report.json").read_text())
        assert report["branch"]==tag and report["sample_steps"]==report["step"]==steps
        assert report["min_cfl_margin"]>=1
        np.testing.assert_allclose(report["time_myr"],20.,atol=1.e-12,rtol=0)
        curves[tag],results[tag]=read(tag,path,initial,"order",steps)
        t,g=np.loadtxt(path/"calls.csv",delimiter=",",skiprows=1)[:,1:3].T
        np.testing.assert_allclose(t,np.linspace(0.,20.,steps+1),atol=1.e-12,rtol=0)
        fields[tag]=g
        u=np.minimum(t/10.,1.)
        if tag=="cycle":
            u=np.where(u<=1/3,3*u,np.where(u<=2/3,2-3*u,3*u-2))
        np.testing.assert_allclose(g,.003+.027*u*u*(3.-2.*u),atol=1.e-15,rtol=0)
        area=np.sum(.5*(g[1:]+g[:-1])*np.diff(t))
        np.testing.assert_allclose(area,.465,rtol=1.e-12)
        results[tag]["integral_a0_myr"]=float(area)
    g,h=fields["cycle"],fields["slow"]
    np.testing.assert_allclose(g[steps//2:],h[steps//2:],atol=1.e-15,rtol=0)
    mismatch=float(np.max(abs(np.sort(g[:-1])-np.sort(h[:-1]))))
    assert mismatch<1.e-15 and np.max(abs(g-h))>.01
    results["max_sample_mismatch_a0"]=mismatch
    diff={k:curves["cycle"][k]-curves["slow"][k] for k in sorted(curves["slow"]) if k!="radius_kpc"}
    r=initial["radius_kpc"]
    results["outer3"]={k:float(v[-3:].mean()) for k,v in diff.items()}
    results["D_dex"]={k:results["cycle"][k]-results["slow"][k] for k in results["slow"]
                      if k.startswith(("gravity_","rotation_"))}
    data=dict(radius_kpc=r,**diff)
    np.savetxt("delta.csv",np.column_stack(list(data.values())),delimiter=",",header=",".join(data),comments="")
    if steps==400:
        earlier=table(Path("coarse/delta.csv"))
        np.testing.assert_array_equal(earlier["radius_kpc"],r)
        results["resolution"]={}
        for k,v in diff.items():
            d=v-earlier[k]
            nv=np.linalg.norm(v)
            results["resolution"][k]=dict(outer3_change=float(d[-3:].mean()),max_change=float(np.max(abs(d))),
                                            relative_l2=float(np.linalg.norm(d)/nv) if nv else None)
        q,w=[records(root/tag,steps) for tag in tags]
        cycle,slow=q[0],w[0]
        for a,tag in zip((cycle,slow),tags):
            np.testing.assert_array_equal(a["external_a0"][:,0],fields[tag])
        ds=slow["inward_ms2"]-cycle["inward_ms2"]
        impulse=np.vstack([np.zeros(7),np.cumsum(.5*(ds[:-1]+ds[1:])*np.diff(t)[:,None]*SEC_MYR/1000.,axis=0)])
        traces=dict(time_myr=t,cycle_a0=g,slow_a0=h,integrated_kms=impulse[:,-3:].mean(axis=1))
        for k,col in VEL.items():
            dv=cycle[k]-slow[k]
            np.testing.assert_allclose(dv[-1],diff[col],atol=2.e-8,rtol=0)
            traces[k]=dv[:,-3:].mean(axis=1)
        results["outer_at_myr"]={m:{k:float(a[20*m]) for k,a in traces.items()} for m in (5,10,15,20)}
        results["work_difference"]={k:float(q[1][k][-1]-w[1][k][-1]) for k in
                                    ("dE_E0","residual_momentum_E0","residual_density_E0","dL_L0","residual_L0")}
        np.savetxt("traces.csv",np.column_stack(list(traces.values())),delimiter=",",header=",".join(traces),comments="")
    save_result(results)
    fig,axs=plt.subplots(1,2,figsize=(7.5,3.1),gridspec_kw={"wspace":.33})
    a,b=axs
    a.plot(t,h,color="#195a86",label="Slow")
    a.plot(t,g,ls="--",color="#bf4513",label="Cycle")
    a.set(xlim=(0,20),ylim=(0,.047),xlabel="Time (Myr)",ylabel=r"$g_{\rm ext}/a_0$")
    a.text(.04,.94,"a   Imposed field",weight="bold",transform=a.transAxes,va="top")
    a.legend(loc="upper left",ncol=2,frameon=False,bbox_to_anchor=(0,.85),columnspacing=1,handlelength=1.6)
    b.axhline(0,color=".7",lw=.8)
    b.plot(r,diff["mean_vr_kms"],"-o",ms=4,color="#195a86",label=f"{steps} steps")
    if steps==400:
        b.plot(r,earlier["mean_vr_kms"],"--s",ms=5,mfc="none",color="#bf4513",label="200 steps")
        b.legend(loc="upper left",bbox_to_anchor=(0,.85),ncol=2,columnspacing=.7,frameon=False,handlelength=1.4)
    b.set(xlabel="Radius (kpc)",ylabel=r"$\Delta v_R$ (km s$^{-1}$)")
    lo,hi=b.get_ylim()
    b.set_ylim(lo-.06*(hi-lo),hi+.54*(hi-lo))
    b.text(.04,.94,"b   Cycle minus slow",transform=b.transAxes,weight="bold",va="top")
    for ax in axs:
        ax.tick_params(top=True,right=True)
    finish(fig,"order")


if __name__=="__main__":
    plt.rcParams.update({"font.size":10,"xtick.direction":"in","ytick.direction":"in"})
    if sys.argv[1]=="frozen":
        frozen()
    else:
        assert sys.argv[1] in ("200","400")
        measure(int(sys.argv[1]))
