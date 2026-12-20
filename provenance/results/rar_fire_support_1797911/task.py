"""Summarize the m11h projected velocity and intrinsic momentum diagnostics."""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(name,**cuts):
    with open(name+".csv") as f:
        return [t for t in csv.DictReader(f) if all(t[k]==str(v) for k,v in cuts.items())]


def values(data,key):
    return np.array([float(t[key]) for t in data])


def save(name,rows):
    with open(name+".csv","x",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def avg(a):
    return np.mean(a**2)**.5


r = np.arange(7.25,10.,.5)
local = read("local",host="m11h",angle=90,n=512,beam=2)
gas = read("rings",host="m11h",angle=90,axis="fixed",beam=2,flat=0)
for rows in (gas,local):
    np.testing.assert_array_equal(values(rows,"r"),r)
for k in ("gas","total"):
    np.testing.assert_allclose(values(gas,k),values(local,"full_"+k),atol=1.e-7,rtol=0.)
np.testing.assert_allclose(sum(values(gas,k) for k in ("total","azimuthal","radial","vertical")),
                           values(gas,"gas"),atol=1.e-8,rtol=0.)
parts = {}
summary = []
for tracer in ("all","neutral_proxy"):
    for n in (512,384,256):
        for b in (1.,1.5,2.):
            for H in (3.,6.,10.):
                rows = read("budget",n=n,width=b,height=H,tracer=tracer)
                np.testing.assert_array_equal(values(rows,"r"),r)
                d = {k:values(rows,k) for k in ("deficit","az_variance","radial","vertical_flux",
                                                "pressure","unclosed","vphi","force","vr")}
                d["kinetic"] = d["az_variance"]+d["radial"]+d["vertical_flux"]
                np.testing.assert_allclose(d["deficit"],d["kinetic"]+d["pressure"]+d["unclosed"],
                                           atol=1.e-8,rtol=0.)
                summary.append(dict(tracer=tracer,n=n,width=b,height=H,deficit=avg(d["deficit"]),
                                    pressure=avg(d["pressure"]),kinetic=avg(d["kinetic"]),
                                    after_pressure=avg(d["deficit"]-d["pressure"]),residual=avg(d["unclosed"]),
                                    force=avg(d["force"]),fraction=avg(d["unclosed"])/avg(d["deficit"])))
                if (n,b,H)==(512,1.5,6.):
                    parts[tracer]=d
save("support",summary)
for tracer in parts:
    selected = [t for t in summary if t["tracer"]==tracer]
    for k in ("fraction","residual","pressure"):
        print(tracer,k,*[fn(t[k] for t in selected) for fn in (min,max)])

plt.rcParams.update({"font.size":10,"legend.fontsize":10,"xtick.direction":"in",
                     "ytick.direction":"in","pdf.fonttype":42})
fig,ax = plt.subplots(2,2,sharex=True,figsize=(9,7),
                      gridspec_kw={"wspace":.24,"hspace":0})
a,b,c,d = ax.ravel()
black,blue,orange,green = "#222222","#0068ad","#bb4400","#00856a"
for panel,title in zip((a,b,c,d),("Projected speeds","Contributions to the fitted speed",
                                   "Intrinsic gas motion","Radial momentum balance")):
    panel.set_xlim(7.1,9.9)
    panel.set_xticks([7.5,8.,8.5,9.,9.5])
    panel.tick_params(top=True,right=True)
    panel.text(.045,.93,title,transform=panel.transAxes,weight="bold")
for panel in (c,d):
    panel.set_xlabel(r"$R$ (kpc)")
for panel in (a,b,c):
    panel.set_ylabel(r"$V$ (km s$^{-1}$)" if panel!=b else r"$\Delta V$ (km s$^{-1}$)")
d.set_ylabel(r"$10^3$ km$^2$ s$^{-2}$")
for k,color,ls,name in (("gas",black,"o-","Gas"),("total_cell",blue,"s--","Total"),
                         ("Q_cell",orange,"^-.","QUMOND")):
    a.plot(r,values(local,k),ls,color=color,ms=4,label=name)
a.set_ylim(89,133)
b.axhline(0,color="0.65",lw=.7)
for k,color,ls,name in (("azimuthal",blue,"o-","Azimuthal"),("radial",green,"s--","Radial"),
                         ("vertical",orange,"^-.","Vertical")):
    b.plot(r,values(gas,k),ls,color=color,ms=4,label=name)
b.set_ylim(-33,33)
t = parts["all"]
c.plot(r,np.sqrt(t["force"]),"s--",color=blue,label=r"$\sqrt{\langle -R g_R \rangle}$")
c.plot(r,t["vphi"],"o-",color=black,label=r"$\langle v_\phi \rangle$")
c.set_ylim(71,122)
d.axhline(0,color="0.65",lw=.7)
for k,color,ls,name in (("deficit",black,"o-","Deficit"),("kinetic",blue,"s--","Kinetic"),
                        ("pressure",orange,"^-.","Thermal"),("unclosed",green,"D:","Residual")):
    d.plot(r,t[k]/1000,ls,color=color,ms=4,label=name)
d.set_ylim(-7,17)
for panel in (a,b,c,d):
    panel.legend(loc="upper left",bbox_to_anchor=(.013,.91),frameon=False,
                 ncol=2,handlelength=1.7,columnspacing=1.,handletextpad=.5)
fig.subplots_adjust(left=.086,right=.987,top=.982,bottom=.081)
fig.savefig("m11h.pdf")
fig.savefig("m11h.png",dpi=133)
print("FIRE_SUPPORT_VERIFIED")
