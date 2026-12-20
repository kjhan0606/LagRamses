"""Compare growth and velocity changes without identifying the control with Lambda CDM."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def read(name):
    return json.loads(Path(name+".json").read_text())

early,late,flow,control = map(read,("early","late","flow","control"))
assert early["site"]==late["site"]==flow["site"]==control["site"]=="l_PP"
assert flow["centre"]==control["centre"]
assert early["radius_ckpc_h"]==late["radius_ckpc_h"]
for k in ("q","n","q-n"):
    assert flow["fields"][k]==control["fields"][k]
for k in "qln":
    np.testing.assert_allclose([row["a"] for row in flow["inputs"][k][:2]],
                               [early["aexp"],late["aexp"]],rtol=1e-11,atol=0)
for k in "ql":
    np.testing.assert_allclose(early["fine"]["initial_msun"][k], late["fine"]["initial_msun"][k],
                               rtol=1.e-11,atol=0)
out = dict(mass={}, velocity={})
for name,t in zip(("early","late"),(early,late)):
    m=t["fine"]
    gap=m["lcdm_minus_q_msun"]
    initial=m["initial_gap_msun"]
    gravity=m["q_minus_newton_msun"]
    np.testing.assert_allclose(initial+m["lcdm_minus_newton_change_msun"]-gravity,gap,rtol=1e-12)
    out["mass"][name]=dict(z=1/t["aexp"]-1,initial_fraction=initial/gap,
                            gravity_over_gain=gravity/m["change_msun"]["q"],
                            gravity_over_gap=-gravity/gap, gain_msun=m["change_msun"])

radii=sorted(map(int,flow["fields"]["q-l"]))
assert radii==[8,16,32,40]
for r in radii:
    out["velocity"][r]={}
    for mode in ("centred","nonaffine"):
        a,b,c=[flow["fields"][k][str(r)][mode] for k in ("q-n","n-l","q-l")]
        assert a["cells"]==b["cells"]==c["cells"]
        # c = a + b, so twice a.c is |a|^2 + |c|^2 - |b|^2.
        x,y,z=[row["rms_ms"]["change"] for row in (a,b,c)]
        assert abs(x-y)<=z<=x+y
        signed=(x*x+z*z-y*y)/(2*z*z)
        assert abs(signed)<=x/z+1e-12
        out["velocity"][r][mode]=dict(qn_ms=x,nl_ms=y,ql_ms=z,switch_over_gap=x/z,
                                          switch_projection=signed, inherited_projection=c["inherited_projection"],
                                          endpoint_residual=c["physical_endpoint_error"])
Path("summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
plt.rcParams.update({"font.family":"serif","mathtext.fontset":"stix","font.size":10,
                     "pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,(left,right)=plt.subplots(1,2,figsize=(8.2,3.98))
fig.subplots_adjust(left=.103,right=.978,bottom=.166,top=.98,wspace=.30)
for ax in (left,right):
    ax.set_yscale("log")
    ax.tick_params(which="both",right=True,top=True)
    ax.grid(axis="y",lw=.5,color=".89")
    ax.set_axisbelow(True)
blue,red,grey="#155982","#b3411f","#5c5f67"
for i,(key,title,color) in enumerate([("l",r"$\Lambda$CDM",blue),("q","QUMOND",red),("n","Newtonian baryons",grey)]):
    x=np.array([0,1])+(i-1)*.208
    y=[t["fine"]["change_msun"][key] for t in (early,late)]
    left.bar(x,np.asarray(y)-1e4,bottom=1e4,width=.18,color=color,label=title)
left.set_xticks([0,1],[r"$98.25$",r"$84.47$"])
left.set_ylim(1e4,5e9)
left.set_xlim(-.5,1.5)
left.set_ylabel(r"Gas mass gain since $z=99$ ($M_\odot$)")
left.set_xlabel(r"Redshift $z$")
left.legend(loc="upper left",frameon=False,handlelength=1.1)
x=np.array(radii)*100000/16384
for key,color,marker,lab in [("ql_ms",blue,"s",r"QUMOND $-$ $\Lambda$CDM"),
                             ("qn_ms",red,"o",r"QUMOND $-$ Newtonian baryons")]:
    for mode,ls in [("centred","-"),("nonaffine","--")]:
        y=[out["velocity"][r][mode][key] for r in radii]
        right.plot(x,y,ls,marker=marker,mfc="white",ms=5,lw=1.4,color=color,
                   label=lab if mode=="centred" else None)
right.set_xlim(30,264)
right.set_ylim(.0006,8e4)
right.set_yticks(10.**np.arange(-3,5))
right.set_ylabel(r"RMS difference in velocity change (m s$^{-1}$)")
right.set_xlabel(r"Comoving radius ($h^{-1}$ kpc)")
right.legend(loc="upper left",frameon=False,handlelength=1.5)
right.text(.96,.044,"Dashed curves remove\nthe linear velocity gradient",ha="right",va="bottom",
           transform=right.transAxes)
fig.savefig("gas.pdf",metadata={"CreationDate":None})
fig.savefig("gas.png",dpi=155)
