"""Display thermal mass profiles from the same physical aperture at l_PP."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

a = json.loads(Path("summary.json").read_text())
assert a["site"]=="l_PP"
data = np.load("spectra.npz", allow_pickle=False)
old = np.load("centre.npz", allow_pickle=False)
plt.rcParams.update({"font.family":"serif","font.size":10,"mathtext.fontset":"stix",
                     "xtick.direction":"in","ytick.direction":"in","pdf.fonttype":42})
fig, axes = plt.subplots(1,2,figsize=(7.1,3.55))
fig.subplots_adjust(left=.108,bottom=.16,top=.97,right=.98,wspace=.32)
for ax, kind, label in zip(axes,("peculiar","expanding"),("Peculiar","Including expansion")):
    for key, name, style, color in (("q1","QUMOND","-","#ad4229"),
                                    ("n1","Newtonian gas",":","#191919"),
                                    ("l1",r"$\Lambda$CDM","-","#056f93")):
        ref = a["states"][key]
        for dv in (.25,4.):
            stem = f"{key}_{kind}_{dv}_"
            v = data[stem+"velocity"]
            m = data[stem+"integrated"]
            np.testing.assert_allclose(np.diff(v), dv, atol=0, rtol=0)
            np.testing.assert_allclose(m.sum(), ref["mass_hi_msun"], rtol=1.e-12)
            np.testing.assert_allclose(m@v, data[stem+"momentum"].sum(), atol=2.e-6, rtol=1.e-12)
            mean = (m@v)/m.sum()
            width = np.sqrt((m@(v-mean)**2)/m.sum())
            print(key,kind,dv,mean,width)
            if dv==.25:
                v0 = old[stem+"velocity"]
                m0 = old[stem+"integrated"]
                if kind=="peculiar":
                    np.testing.assert_array_equal(v,v0)
                    np.testing.assert_allclose(m,m0,atol=1.e-8,rtol=1.e-12)
                else:
                    span = ref[kind]["cell_velocity_span_kms"]
                    def amp(vel, mass):
                        return abs(mass @ np.exp(2j*np.pi*vel/span))/mass.sum()
                    before, after = amp(v0,m0),amp(v,m)
                    print("cell period", key, span, before, after)
                    assert after < 1.e-12 and span > 2*dv
                    var0 = (m0@((v0-(m0@v0)/m0.sum())**2))/m0.sum()
                    np.testing.assert_allclose(width**2-var0,span**2/12,rtol=1.e-9,atol=1.e-10)
                ax.plot(v,m/m.sum()/dv,style,color=color,lw=1.6,label=name)
    ax.text(.04,.965,label,va="top",transform=ax.transAxes)
    ax.set_xlim((-12,12) if kind=="peculiar" else (-105,105))
    ax.set_ylim(0,ax.get_ylim()[1]*(1.09 if kind=="peculiar" else 1.57))
    ax.tick_params(top=True,right=True)
    ax.set_xlabel(r"$v_z$ (km s$^{-1}$)")
    ax.set_ylabel(r"$M^{-1}\,dM/dv_z$ (s km$^{-1}$)")
axes[1].legend(loc="upper right",bbox_to_anchor=(1.,.89),fontsize=10,frameon=False,handlelength=1.1,
               borderaxespad=.2,handletextpad=.4)
fig.savefig("profiles.pdf")
fig.savefig("preview.png",dpi=160)
