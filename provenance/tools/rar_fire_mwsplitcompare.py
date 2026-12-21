"""Verify the additive velocity budget and quantify bias in the original sightlines."""
import csv
from itertools import product
import numpy as np
import matplotlib.pyplot as plt

keys = ("orientation", "pixel", "height", "azimuthal", "radial", "vertical")
extra = ("geometry_total", "motion_total", "total", "thin_gap", "true_gap")
hosts = ("m12i","m12f","m12m")


def table(path):
    with open(path+".csv") as stream:
        return list(csv.DictReader(stream))


def save(name, rows):
    with open(name+".csv", "x", newline="") as stream:
        t = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        t.writeheader()
        t.writerows(rows)


def tag(z):
    return (z["host"],int(z["az"]),int(z["inc"]),float(z["beam"]),z["geometry"])


def profile(rows, key):
    return np.array([float(z[key]) for z in rows])


def contrast(a,b):
    diff = np.log10((a/b)**2)
    return diff[6:].mean()-diff[:6].mean()


def label(a,b):
    if abs(abs(a)-abs(b)) < .0001:
        return "tie"
    return "native" if abs(a)<abs(b) else "Q"


def groups(rows):
    out = {}
    for z in rows:
        out.setdefault(tag(z),[]).append(z)
    for block in out.values():
        np.testing.assert_array_equal(profile(block,"r"),np.arange(7.25,14.,.5))
    assert len(out)==144
    return out


def rms(x):
    return np.sqrt(np.mean(x*x))


def verify():
    ref = {tag(z): z for z in table("reference")}
    assert len(ref)==432
    measured = {}
    for j, host in enumerate(hosts):
        before = groups(table(f"recovered{j}"))
        change = groups(table(f"increments{j}"))
        for z in table(f"terms{j}"):
            k = tag(z)
            assert k[0]==host and k not in measured
            values = np.array([float(z[x]) for x in keys+extra])
            np.testing.assert_allclose(values[-5:], [float(ref[k][name]) for name in extra], atol=1.e-12,rtol=0.)
            np.testing.assert_allclose([values[:3].sum(),values[3:6].sum(),values[:6].sum()],
                                       values[6:9], atol=1.e-12,rtol=0.)
            cn,cq,gas,tn,tq = [profile(before[k],name) for name in ("injected_N","injected_Q","gas","thin_N","thin_Q")]
            pix,sub,az,vr,vz = [profile(change[k],name) for name in ("true_pixel","true_subpixel","azimuthal","radial","vertical")]
            np.testing.assert_allclose(cn+az+vr+vz,gas,atol=1.e-8,rtol=0.)
            np.testing.assert_allclose([contrast(pix,tn),contrast(sub,pix),contrast(cn,sub)], values[:3],atol=1.e-12,rtol=0.)
            # Use the ratio of the final and initial speeds to check the integral independently.
            step = gas-cn
            slope = np.divide(2*np.log10(gas/cn),step,out=2/(np.log(10)*cn),where=np.abs(step)>1.e-6)
            expected = []
            for dv in (az,vr,vz):
                term = slope*dv
                expected.append(term[6:].mean()-term[:6].mean())
            np.testing.assert_allclose(values[3:6],expected,atol=1.e-9,rtol=0.)
            view = dict(z)
            # Repeat the decisions after removing one physical velocity increment at a time.
            for name, dv in (("gas",0.),("no_phi",az),("no_R",vr),("no_z",vz),("only_phi",vr+vz)):
                speed = gas-dv
                for model,n,q in (("thin",tn,tq),("ideal",cn,cq)):
                    view[model+"_"+name] = (label(contrast(speed,n),contrast(speed,q))
                                           if speed.min()>0 else "failed")
            measured[k] = view
    assert set(measured) == set(ref)
    return list(measured.values())


def report(rows):
    summary, decisions = [], []
    for obj, inc, beam, geo in product((*hosts,"all"), (45,60,75), (.5,1.,2.), ("true","light")):
        block = [z for z in rows if (obj=="all" or z["host"]==obj)
                 and (int(z["inc"]),float(z["beam"]),z["geometry"])==(inc,beam,geo)]
        assert len(block)==(24 if obj=="all" else 8)
        info = dict(host=obj, inc=inc, beam=beam, geometry=geo)
        for field in keys+extra:
            x = profile(block,field)
            sep = "true_gap" if field in (*keys[3:],"motion_total") else "thin_gap"
            summary.append(dict(**info,term=field,n=len(x),mean=x.mean(),rms=rms(x),
                                median_abs=np.median(abs(x)),max_abs=abs(x).max(),
                                comparison="" if field.endswith("_gap") else sep,
                                above_gap="" if field.endswith("_gap") else int((abs(x)>abs(profile(block,sep))).sum())))
        for model, case in product(("thin","ideal"), ("gas","no_phi","no_R","no_z","only_phi")):
            labs = [z[model+"_"+case] for z in block]
            decisions.append(dict(**info,model=model,case=case,**{s:labs.count(s) for s in ("native","Q","tie","failed")}))
    save("budget",summary)
    save("changes",decisions)
    save("individual",rows)
    return summary


def plot(summary):
    names = ("Orientation","Pixel","Height","Azimuthal","Radial","Vertical","Gas motion","Model gap")
    terms = (*keys,"motion_total","true_gap")
    fig, axes = plt.subplots(1,3, figsize=(10.5,4.),sharex=True,sharey=True,gridspec_kw={"wspace":0})
    for ax,host in zip(axes,hosts):
        ax.set_ylim(7.65,-1.7)
        ax.set_yticks(np.arange(len(names)),names)
        ax.tick_params(direction="in", top=True, right=True, labelsize=10)
        ax.text(.05,.95,host,va="top",transform=ax.transAxes,fontsize=10)
        for geo,dy,color,title in (("light",-.16,"#206598","Inferred"),("true",.16,"#d4802b","Known")):
            x = {z["term"]: z["rms"] for z in summary if (z["host"],z["inc"],z["beam"],z["geometry"])==(host,60,1.,geo)}
            ax.barh(np.arange(len(terms))+dy,[x[k] for k in terms],height=.29,color=color,label=title)
        ax.axhline(5.5,color="0.4",lw=.65)
        ax.set_xlabel("RMS (dex)")
        ax.locator_params(axis="x",nbins=4,prune="upper")
    axes[-1].legend(loc="upper right", frameon=False, fontsize=10, handlelength=1.,labelspacing=.1,borderaxespad=.3)
    fig.subplots_adjust(left=.13,right=.99,bottom=.14,top=.98)
    fig.savefig("budget.png",dpi=155)
    fig.savefig("budget.pdf")
    plt.close(fig)


if __name__=="__main__":
    plot(report(verify()))
    print("MW_SPLIT_COMPARISON_VERIFIED")
