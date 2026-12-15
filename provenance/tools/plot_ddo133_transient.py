"""Six-ring DDO 133 transient and sensitivity to numerical changes."""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

with open("sensitivity.csv") as f:
    rows=list(csv.DictReader(f))
with open("audit.csv") as f:
    audit=list(csv.DictReader(f))
assert len(rows)==48 and len(audit)==576
for k in ("mass_error","angular_error","depth","max_radial","max_tangential","min_fraction"):
    print(k,min(float(r[k]) for r in audit),max(float(r[k]) for r in audit))
plt.rcParams.update({"font.family":"STIXGeneral","font.size":11,"mathtext.fontset":"stix",
                     "pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes=plt.subplots(1,2,figsize=(8.4,4.25),sharex=True,sharey=True,gridspec_kw={"wspace":0})
for ax,kind,title in zip(axes,("contrast","nonlinear"),("QUMOND versus DC14","Departure from linear response")):
    part=[r for r in rows if r["kind"]==kind and r["rings"]=="6"]
    t=np.array([int(r["myr"]) for r in part])
    np.testing.assert_array_equal(t,np.arange(10,121,10))
    ax.tick_params(top=True,right=True)
    ax.text(.05,.94,title,transform=ax.transAxes)
    for k,label,c,style in (("finest","Signal","#1a2939","-"),("gravity","Gravity grid","#cc4b18","--"),
                            ("gas","Gas grid","#0072ae","-."),("wall","Boundary","#00805c",":")):
        y=np.array([float(r[k]) for r in part])
        assert min(y)>0
        ax.semilogy(t,y,style,color=c,lw=1.8,label=label,marker="o" if k=="finest" else None,ms=3)
    ax.legend(loc="upper left",bbox_to_anchor=(.015,.92),frameon=False,ncol=2,handlelength=1.8,columnspacing=.9)
    ax.set_xlabel("Time (Myr)")
    ax.grid(axis="y",lw=.4,color=".86")
    ax.set_xlim(4,126)
    ax.set_xticks(range(20,121,20))
    ax.set_ylim(1e-8,1e4)
    ax.set_yticks(10.**np.arange(-8,2))
    for row in part:
        print(kind,*[row[k] for k in ("myr","finest","gravity","gas","wall")])
axes[0].set_ylabel(r"Six-ring norm (km s$^{-1}$)")
fig.subplots_adjust(left=.10,right=.985,top=.98,bottom=.14)
for ext in ("pdf","png"):
    fig.savefig("transient."+ext,dpi=150)
