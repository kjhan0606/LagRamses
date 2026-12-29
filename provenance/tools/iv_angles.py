"""Resolve the angular force response parallel and oblique to the applied field."""
import csv
from pathlib import Path
import json
import numpy as np
import matplotlib.pyplot as plt


def analyse(rows, info):
    groups = {k:[a for a in rows if a["source"]==k] for k in {a["source"] for a in rows}}
    def get(k, q):
        return np.array([float(a[q]) for a in groups[k]])
    def moment(k, m):
        return get(k,m+"_cos_a0")+1j*get(k,m+"_sin_a0")

    base = get("disc","mean_a0")
    r = get("disc","radius_kpc")
    assert len(r)==12 and np.all(base>0) and np.all(np.diff(r)>0)
    for key in groups:
        np.testing.assert_array_equal(r,get(key,"radius_kpc"))
    values, summary = [], {}
    for prefix, zero in (("u","disc"), ("t","disc_pair")):
        for angle in (0,45,90):
            key = prefix+str(angle)
            contrast = np.log10(get(key,"mean_a0")/get(zero,"mean_a0"))
            result = dict(dlog_g=contrast)
            stats = dict(last_dlog_g=contrast[-1])
            for n, m in enumerate(("dipole","quad","third"),1):
                rot = np.exp(-1j*n*np.deg2rad(angle))
                z = (moment(key,m)-moment(zero,m))*rot/base
                total = (moment(key,m)-moment("disc",m))*rot/base
                result[m+"_along"] = z.real
                result[m+"_cross"] = z.imag
                result[m+"_total_along"] = total.real
                result[m+"_total_cross"] = total.imag
                power = lambda a: np.mean(abs(a)**2)
                stats[m] = dict(last_along=z[-1].real,last_cross=z[-1].imag,
                    cross_power=power(z.imag)/power(z) if power(z)>0 else None,
                    total_cross_power=power(total.imag)/power(total) if power(total)>0 else None,
                    rms=np.sqrt(power(z)))
                row = info[m][{0:"parallel",45:"diagonal",90:"perpendicular"}[angle]]
                if prefix=="t":
                    np.testing.assert_allclose(stats[m]["rms"],row["rms"],rtol=1.e-10)
            summary[key] = stats
            for j, radius in enumerate(r):
                values.append(dict(job=info["job"],source=key,radius_kpc=radius,
                                   **{k:v[j] for k,v in result.items()}))
    return values,summary


def draw(rows):
    plt.rcParams.update({"font.size":10, "xtick.direction":"in","ytick.direction":"in",
                         "mathtext.fontset":"stix","pdf.fonttype":42})
    fig, axes = plt.subplots(2,2,figsize=(7.3,5.65),sharex=True,sharey="row",
                             gridspec_kw=dict(hspace=0,wspace=0))
    for i,(m,ylabel) in enumerate([("dipole",r"$m=1$ response (%)"),
                                   ("quad",r"$m=2$ response (%)")]):
        span = []
        for j,part in enumerate(("along","cross")):
            ax = axes[i,j]
            ax.axhline(0,color=".66",lw=.75)
            ax.tick_params(which="both",top=True,right=True)
            for tag, label, color, ls, mk in [
                 ("u0","No companions","#454749","--",""),
                 ("t0","0°","#126091","-","o"),
                 ("t45","45°","#bb401d","-","s"),
                 ("t90","90°","#118271","-","^")]:
                use = [a for a in rows if a["source"]==tag]
                v = np.array([a[m+"_"+part] for a in use])*100
                ax.plot([a["radius_kpc"] for a in use],v,ls=ls,color=color,label=label,
                        marker=mk,ms=3.8,mfc="white",lw=1.3)
                span.extend(v)
            ax.text(.045,.94,"abcd"[2*i+j]+"   "+("Cosine" if j==0 else "Sine"),
                    transform=ax.transAxes,va="top",weight="bold")
            if j==0:
                ax.set_ylabel(ylabel)
            if i==1:
                ax.set_xlabel("Radius (kpc)")
        lo,hi=min(0.,min(span)),max(0.,max(span))
        axes[i,0].set_ylim(lo-.08*(hi-lo),hi+(.66 if not i else .31)*(hi-lo))
    axes[0,1].legend(loc="upper left",bbox_to_anchor=(.012,.84),ncol=2,frameon=False,
                     columnspacing=.85,borderpad=0.,handletextpad=.4,handlelength=1.5,fontsize=10)
    for ext in ("pdf","png"):
        fig.savefig("angles."+ext,dpi=180,bbox_inches="tight")


if __name__=="__main__":
    with open("harmonics.csv") as f:
        data = list(csv.DictReader(f))
    out,results = [],{}
    info = json.loads(Path("summary.json").read_text())
    for model in info:
        job = model["job"]
        assert job not in results
        rows,results[job] = analyse([a for a in data if a["job"]==job and a["model"]=="QUMOND"],model)
        out.extend(rows)
    with open("response.csv","x",newline="") as f:
        table=csv.DictWriter(f,fieldnames=out[0],lineterminator="\n")
        table.writeheader()
        table.writerows(out)
    ref = min(info,key=lambda a:a["dx_pc"])["job"]
    draw([a for a in out if a["job"]==ref])
    Path("response.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
