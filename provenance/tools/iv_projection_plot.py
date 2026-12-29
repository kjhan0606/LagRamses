"""Show a controlled projected velocity signal and separate FIRE-2 viewing effects."""
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


def read(name):
    with open(name) as f:
        return list(csv.DictReader(f))


def save(fig,name):
    for ext in ("pdf","png"):
        fig.savefig(name+"."+ext,dpi=180,bbox_inches="tight")
    plt.close(fig)


def orbit():
    rows = read("project.csv")
    ref = json.loads(Path("result.json").read_text())
    fig,ax = plt.subplots(figsize=(5.5,3.8))
    ax.axhspan(-1.,0.,facecolor="#f1f2f4")
    ax.axhline(0.,color=".55",lw=.8)
    for t,color in ((20,"#715787"),(50,"#008069"),(100,"#a63d12")):
        sample = [row for row in rows if float(row["time_myr"])==t and row["radial_range"]=="outer3"]
        x,y = [np.array([float(row[k]) for row in sample]) for k in ("angle_deg","delta_kms")]
        np.testing.assert_array_equal(x,np.arange(180))
        mean = ref["contrast_"+str(t)]["outer3"]["uniform_mean_kms"]
        np.testing.assert_allclose(y.mean(),mean,atol=1.e-12)
        ax.plot(np.r_[x,180.],np.r_[y,y[0]],color=color,lw=1.6,label=f"{t} Myr")
    ax.set(xlim=(0,180),ylim=(-1.,2.6),xticks=np.arange(0,181,30),
           xlabel="Line of nodes relative to companion (degrees)",
           ylabel=r"Signed velocity difference (km s$^{-1}$)")
    ax.text(.035,.94,"DDO 154 model, 5.88–7.05 kpc",weight="bold",transform=ax.transAxes,va="top")
    ax.legend(loc="upper left",frameon=False,bbox_to_anchor=(.01,.895),ncol=3,
              handlelength=1.6,columnspacing=1.,handletextpad=.45)
    ax.tick_params(top=True,right=True)
    save(fig,"sightline")


def sample():
    data,views = read("summary.csv"),read("gas.csv")
    hosts = sorted({a["host"] for a in data if int(a["passes"])==14})
    assert len(hosts)==5
    fig,(a,b) = plt.subplots(2,1,sharex=True,figsize=(5.6,6.),gridspec_kw={"hspace":0})
    x=np.arange(len(hosts))
    shifts = []
    rows = []
    for i,host in enumerate(hosts):
        summaries = [s for s in data if s["host"]==host and s["mode"]=="sky"]
        assert len(summaries)==3
        shift=abs(float(summaries[0]["field_shift_dex"]))
        shifts.append(shift)
        for j,s in enumerate(summaries):
            inc=s["inclination"]
            v=[z for z in views if z["host"]==host and z["mode"]=="sky" and z["inclination"]==inc]
            ok=[z for z in v if int(z["valid"])==14]
            assert len(v)==36 and len(ok)==int(s["views"]) and len(ok)>0
            bias=np.array([float(z["D_dex"]) for z in ok])-float(s["true_rotation_dex"])
            np.testing.assert_allclose(np.linalg.norm(bias)/np.sqrt(len(bias)),float(s["rms_bias"]))
            assert sum(abs(bias)>shift)==int(s["beyond_shift"])
            rows.append(dict(host=host,inclination=inc,accepted=len(ok),field_dex=shift,
                         viewing_rms_dex=float(s["rms_bias"]),larger_than_field=int(s["beyond_shift"]),
                         poor_coverage=sum(float(z["min_neff"])<100 for z in v),
                         ill_conditioned=sum(not z["max_condition"] or float(z["max_condition"])>10 for z in v),
                         negative_only=sum(int(z["valid"])<14 and float(z["min_neff"])>=100 and
                                    bool(z["max_condition"]) and float(z["max_condition"])<=10 for z in v)))
    for j,(ang,color,marker) in enumerate([("45","#13648b","o"),("60","#ad410d","s"),("75","#008268","^")]):
        subset=[d for d in rows if d["inclination"]==ang]
        a.plot(x+(j-1)*.18,[d["viewing_rms_dex"] for d in subset],marker,ms=5.4,
               ls="none",color=color,label=ang+"°")
        b.bar(x+(j-1)*.22,[d["accepted"] for d in subset],width=.195,color=color)
    a.plot(x,shifts,"_",ms=31,mew=1.6,color="#29232d",ls="none",label="Field change")
    a.set(ylabel="RAR contrast (dex)",ylim=(-.012,.414),yticks=[0,.1,.2,.3])
    b.set(ylabel="Usable views out of 36",ylim=(0,47),xticks=x,xticklabels=hosts,yticks=[0,9,18,27,36])
    a.text(.035,.945,"a   RMS viewing error and field change",transform=a.transAxes,va="top",weight="bold")
    b.text(.035,.945,"b   All fourteen rings measured",transform=b.transAxes,va="top",weight="bold")
    a.legend(loc="upper left",bbox_to_anchor=(.005,.877),ncol=4,handletextpad=.35,
             handlelength=1.8,frameon=False,columnspacing=1.)
    for ax in (a,b):
        ax.tick_params(top=True,right=True)
    save(fig,"viewing")
    with open("quality.csv","x",newline="") as f:
        tab=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        tab.writeheader()
        tab.writerows(rows)


if __name__=="__main__":
    plt.rcParams.update({"font.size":10,"xtick.direction":"in","ytick.direction":"in",
                         "mathtext.fontset":"stix","pdf.fonttype":42})
    orbit()
    sample()
