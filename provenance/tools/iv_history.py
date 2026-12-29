"""Compare gas motion and RAR residuals using a shared disc preparation."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from g451_contrast import difference


def table(path):
    with path.open() as f:
        rows = list(csv.DictReader(f))
    arr = {k:np.array([float(r[k]) for r in rows]) for k in rows[0]}
    assert len(rows)==7 and np.isfinite(list(arr.values())).all()
    return arr


def read(tag, path, common, mode, steps):
    report = json.loads((path/"report.json").read_text())
    assert report["stage"]=="20myr" and report["mesh"]==128
    assert abs(report["relative_mass_error"])<1.e-8 and report["saved_L2"]<.002
    before = table(path/"initial.csv")
    for k in before:
        if mode=="jump" and k=="gravity":
            continue
        np.testing.assert_allclose(before[k],common[k],rtol=1.e-10,atol=1.e-19)
    a = table(path/"final.csv")
    R = common["radius_kpc"]
    np.testing.assert_array_equal(a["radius_kpc"],R)
    layer = json.loads((path/("final_layer.json" if mode=="jump" else "layer.json")).read_text())
    assert len(layer)==7 and all(x["model"]==tag for x in layer)
    for k in layer[0].keys()-{"model"}:
        values = np.array([x[k] for x in layer])
        if k in a:
            np.testing.assert_allclose(a[k],values,rtol=1.e-12,atol=0)
        a[k]=values
    assert np.isfinite(list(a.values())).all()
    np.testing.assert_allclose(a["total_standard"],a["gravity"],rtol=1.e-12,atol=0)
    np.testing.assert_allclose(a["bar_standard"],a["gbar"],rtol=1.e-12,atol=0)
    metrics = {}
    for weight in ("standard","plane","layer"):
        bar = a["bar_"+weight]
        ref = bar/(-np.expm1(-np.sqrt(bar/1.2e-10)))
        for source in ("gravity","rotation"):
            field = a["total_"+weight] if source=="gravity" else a["rotation"]
            d = difference(R,R[:3],R[-3:],bar,field)
            key = source+"_"+weight
            metrics[key] = d["D_dex"]
            assert np.isfinite(metrics[key])
            a[key] = np.log10(field/ref)
            if weight=="standard":
                np.testing.assert_allclose(metrics[key],report["final"][source]["D_dex"],atol=1.e-12)
    if mode=="ramp":
        assert report["branch"]==tag and abs(report["initial_a0"]-.003)<1.e-15
        assert report["min_cfl_margin"]>=1 and report["step"]==report["sample_steps"]==steps
        np.testing.assert_allclose(report["time_myr"],20.,atol=1.e-12,rtol=0)
        calls = np.loadtxt(path/"calls.csv",delimiter=",",skiprows=1)
        t,g = calls[:,1:3].T
        np.testing.assert_allclose(t,np.linspace(0.,20.,steps+1),rtol=1.e-12)
        np.testing.assert_allclose(g[steps//2:],.003 if tag=="weak" else .03,rtol=1.e-12)
        if tag=="weak":
            np.testing.assert_allclose(g,.003,rtol=1.e-12)
        else:
            assert np.all(np.diff(g)>=-1.e-14)
            np.testing.assert_allclose(g[(9 if tag=="fast" else 5)*steps//20],.0165,rtol=1.e-12)
        integral = np.sum(.5*(g[1:]+g[:-1])*np.diff(t))
        np.testing.assert_allclose(integral,dict(slow=.465,fast=.357,weak=.06)[tag],atol=1.e-12,rtol=0)
        metrics["field_integral_a0_myr"] = float(integral)
    metrics["time_myr"] = report["time_myr"]
    return a,metrics


def compare(mode, steps=200):
    assert steps in (200,400)
    assert mode in ("jump","ramp")
    tags = ("weak","jump") if mode=="jump" else ("weak","fast","slow")
    root = Path("source")
    common = table(root/"weak"/"initial.csv")
    R = common["radius_kpc"]
    data, facts = {}, {}
    for k in tags:
        data[k],facts[k] = read(k,root/k,common,mode,steps)
    pairs = [("jump","weak")] if mode=="jump" else [("slow","fast"),("slow","weak"),("fast","weak")]
    rows, summary = [], {}
    for x,y in pairs:
        name = x+"_minus_"+y
        d = {k:data[x][k]-data[y][k] for k in sorted(data[x]) if k!="radius_kpc"}
        summary[name] = dict(outer3={k:float(v[-3:].mean()) for k,v in d.items()},
                             D_dex={k:facts[x][k]-facts[y][k] for k in facts[x]
                                    if k.startswith(("gravity_","rotation_"))})
        for i,r in enumerate(R):
            rows.append(dict(comparison=name,radius_kpc=r,**{k:val[i] for k,val in d.items()}))
    if mode=="jump":
        old = json.loads((root/"summary.json").read_text())
        p = summary["jump_minus_weak"]
        for k,j in (("mean_vr_kms","r"),("vphi_kms","phi"),("mean_vz_kms","z")):
            np.testing.assert_allclose(p["outer3"][k],old["components"][j]["outer3_mean_change_difference_kms"])
        for k in ("rotation","gravity"):
            np.testing.assert_allclose(p["D_dex"][k+"_standard"],old["final_jump_minus_weak_dex"][k])
    with open("profiles.csv","x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    Path("summary.json").write_text(json.dumps(dict(branches=facts,contrasts=summary),allow_nan=False,indent=2)+"\n")
    x,y = pairs[0]
    plt.rcParams.update({"font.size":10,"xtick.direction":"in","ytick.direction":"in","axes.unicode_minus":True})
    fig,axs=plt.subplots(2,2,figsize=(7.25,5.2),sharex=True,gridspec_kw={"hspace":0,"wspace":.36})
    keys = [("mean_vr_kms",r"a   $\Delta v_R$",r"km s$^{-1}$"),
            ("vphi_kms",r"b   $\Delta v_\phi$",r"km s$^{-1}$"),
            ("gravity","c   RAR from gravity","dex"),
            ("rotation","d   RAR from rotation","dex")]
    for ax,(k,title,unit) in zip(axs.flat,keys):
        ax.axhline(0,color=".72",lw=.8)
        acc = k in ("rotation","gravity")
        for suffix,colour,style,marker in ([("_standard","#195784","-","o"),("_layer","#b44115","--","s")]
                                          if acc else [("","#195784","-","o")]):
            value = data[x][k+suffix]-data[y][k+suffix]
            ax.plot(R,value,linestyle=style,marker=marker,ms=4,color=colour,
                    label="Midplane" if suffix=="_standard" else "Gas layer")
        lo,hi = ax.get_ylim()
        ax.set_ylim(lo,hi+(hi-lo)*(.68 if acc else .50))
        ax.text(.05,.94,title,va="top",transform=ax.transAxes,weight="bold")
        if acc:
            ax.legend(loc="upper left",bbox_to_anchor=(0,.84),frameon=False,ncol=2,
                      borderaxespad=.2,handlelength=1.25,handletextpad=.35,columnspacing=.7)
        ax.set_ylabel(unit)
        ax.tick_params(top=True,right=True)
        ax.set_xticks([2.5,3.5,4.5,5.5])
        ax.ticklabel_format(axis="y",style="plain",useOffset=False)
    for ax in axs[-1]:
        ax.set_xlabel("Radius (kpc)")
    # Leave all annotations in their respective axes.
    axs[0,0].text(.05,.81,x.capitalize()+" minus "+y,transform=axs[0,0].transAxes,va="top")
    fig.subplots_adjust(left=.09,right=.985,bottom=.11,top=.98)
    for ext in ("pdf","png"):
        fig.savefig("response."+ext,dpi=175,bbox_inches="tight")


if __name__=="__main__":
    compare(sys.argv[1])
