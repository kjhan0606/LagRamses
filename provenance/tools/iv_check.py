"""Check the ring data independently and plot field response and streaming shifts."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from g451_contrast import paired

RADII = np.arange(7.25,14.,.5)


def exercise_pair():
    # A constant halo offset cancels at both radii. Flagged radii must not enter D.
    def ring(i,r):
        return dict(radius_kpc=r,g_bar={k:1.e-11 for k in ("base","fine","wide")},
                    g_grav=2.e-11,g_rot=1.e-11 if i<6 else 2.e-11,flags=[])
    profiles = {m:dict(status="stellar_frame",rings=[ring(i,r) for i,r in enumerate(RADII)])
                for m in "lq"}
    profiles["l"]["rings"][1]["flags"].append("unresolved")
    result = paired(dict(models=profiles,aexp=.5),RADII[:6],RADII[6:])["models"]
    for k in ("base","fine","wide"):
        assert result["l"]["streaming_cut"][k]["g_grav"]["D_dex"] is None
        np.testing.assert_allclose(result["q"]["streaming_cut"][k]["g_grav"]["D_dex"],0.,atol=1.e-13)
        np.testing.assert_allclose(result["q"]["streaming_cut"][k]["g_rot"]["D_dex"],np.log10(2.))


def validate(n):
    folder = Path(str(n))
    summary = json.loads((folder/"summary.json").read_text())
    measures = json.loads((folder/"contrasts.json").read_text())
    with (folder/"rings.csv").open() as f:
        rings = list(csv.DictReader(f))
    assert len(rings)==len(measures)*14==len(summary)*26*14
    assert len(summary)==(8 if n==256 else 1)
    with open(f"prior{n}.csv") as f:
        prior = {({"normal":"z","none":"zero"}.get(t["axis"],t["axis"]),
                  float(t["external"]),float(t["radius"])):float(t["Q"])
                 for t in csv.DictReader(f) if abs(float(t["external"]))<=.03}
    assert len(prior)==52
    diff = []
    for k,t in enumerate(measures):
        rows = rings[k*14:k*14+14]
        assert all(int(row["n"])==n and row["host"]==t["host"] and row["axis"]==t["axis"]
                   and float(row["e"])==t["e"] and int(row["sign"])==t["sign"]
                   and row["statistic"]==t["statistic"] for row in rows)
        def values(name):
            return np.array([float(row[name]) for row in rows])
        np.testing.assert_array_equal(values("r_kpc"),RADII)
        if t["host"]=="m11b" and t["statistic"]=="mean":
            for r,x in zip(RADII,values("q")):
                key = (t["axis"],t["e"]*t["sign"],r)
                if key in prior:
                    diff.append(abs(x/prior.pop(key)-1.))
        for name in ("halo","q","stream"):
            x,y = values("bar"),values(name)
            mask = (x>0)&(y>0)&np.isfinite(x)&np.isfinite(y)
            assert t[name]["invalid_kpc"]==RADII[~mask].tolist()
            if not mask.all():
                assert t[name]["D_dex"] is None
                continue
            resid = np.log10(y/x*(1.-np.exp(-np.sqrt(x/1.2e-10))))
            np.testing.assert_allclose(resid[6:].mean()-resid[:6].mean(),t[name]["D_dex"],
                                       rtol=0,atol=1.e-12)
    assert not prior and len(diff)==52
    # The earlier table used twice as many azimuths and subtracted a bulk field.
    print(n,"maximum relative change for 256 vs 512 azimuths",max(diff))
    assert np.isfinite(diff).all()
    return summary


def plot(all_data):
    hosts = sorted(all_data[256])
    rows = []
    for n,table in all_data.items():
        for h,branches in sorted(table.items()):
            for name,a in branches.items():
                v = [x for x in a["field_shifts"].values() if x is not None]
                rows.append(dict(grid=n,host=h,statistic=name,lower_outer=a["lower_outer_gbar"],
                                 valid_directions=len(v),low=min(v,default=None),high=max(v,default=None),
                                 shift=a["mean_shift"],stream_minus_halo=a["stream_minus_halo"]))
    with open("response.csv","x",newline="") as f:
        out = csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    fig,ax = plt.subplots(1,2,figsize=(8.5,4.6),sharey=True,gridspec_kw=dict(wspace=0))
    for panel,title in zip(ax,("QUMOND at fixed baryons","Gas motion in FIRE-2")):
        panel.axvline(0,color=".5",lw=.85,ls=":")
        panel.text(.045,.955,title,transform=panel.transAxes,va="top",fontsize=10)
        panel.tick_params(direction="in",top=True,right=True)
        panel.grid(axis="y",color=".91",lw=.7)
        panel.set_axisbelow(True)
        panel.set_ylim(len(hosts)+.36,-1.45)
    ax[0].set_yticks(np.arange(len(hosts)),labels=hosts)
    for i,h in enumerate(hosts):
        for stat,dy,colour,marker in (("median",-.13,"#006760","o"),("mean",.13,"#aa4717","s")):
            data = all_data[256][h][stat]
            label = "Median force" if stat=="median" else "Mean force"
            for panel,key in zip(ax,("mean_shift","stream_minus_halo")):
                val = data[key]
                if val is None:
                    if stat=="median":
                        panel.text(.75,i,"n/a",transform=panel.get_yaxis_transform(),
                                   color=".25",fontsize=9,ha="center",va="center")
                    continue
                if key=="mean_shift":
                    v = list(data["field_shifts"].values())
                    panel.hlines(i+dy,min(v),max(v),color=colour,lw=1.2)
                panel.plot(val,i+dy,marker,color=colour,ms=4,label=label if i==0 else None)
    ax[0].set_xticks([-.12,-.08,-.04,0,.04])
    ax[0].set_xlim(-.133,.061)
    ax[1].set_xticks([-.5,-.4,-.3,-.2,-.1,0])
    ax[1].set_xlim(-.63,.04)
    ax[0].set_xlabel(r"$D_{\rm strong}-D_{\rm weak}$ (dex)")
    ax[1].set_xlabel(r"$D_{\rm gas}-D_{\rm gravity}$ (dex)")
    ax[0].legend(loc="lower center",ncol=2,frameon=True,edgecolor="none",facecolor="white",framealpha=1,fontsize=10,handletextpad=.1,borderaxespad=.3)
    fig.subplots_adjust(left=.09,right=.985,top=.99,bottom=.13)
    for ext in ("pdf","png"):
        fig.savefig("response."+ext,dpi=165)


if __name__=="__main__":
    exercise_pair()
    plot({n:validate(n) for n in (256,384,512)})
