"""Test the NGC 5105 endpoint fits at six intervening radii without retuning."""
from pathlib import Path
import numpy as np
from rar_outer_speed import (geometries, deposit, gravity, angles, conversion, dm_v2,
                             halo_parameters, read, write)
from matplotlib import pyplot as plt

samples = read(Path("sensitivity.csv"))
galaxy,frame,D,sm,hm,r,phase,pairs,window,sx,hx,angular = next(
    t for t in geometries(intermediate=True) if t[0]=="NGC5105" and t[1]=="HI")
order = np.argsort(np.ravel(pairs))
arc = np.ravel(pairs)[order]
np.testing.assert_array_equal(arc,np.arange(40,69,4))
kernel = np.stack([w for pair in window for w,_ in pair])[order]
response = kernel@np.array([np.interp(phase,np.r_[0.,angles],np.r_[0.,v]) for v in np.eye(len(angles))]).T
out = []
fig,axs = plt.subplots(1,2,figsize=(9.6,4.2),sharey=True,gridspec_kw={"wspace":0})
for ax,(distance,ml,gas) in zip(axs,[(47.2,.5,1.),(56.7,.7,.8)],strict=True):
    d = distance/D
    rad = r*d
    masses = sm*d**2*ml/.5,hm*d**2*gas
    for n in (256,512):
        box = 128.*d
        planes = [deposit(xy*angular*d,m,n,box) for xy,m in zip((sx,hx),masses)]
        bar,q = gravity(n,box,planes,rad)
        assert np.all(bar>0) and np.all(q>0)
        target = response@np.sqrt(q*rad/conversion)
        for variant,color,style,label in [("shared","#23476c","o-","NFW, original range"),
                                          ("wide","#b6450f","s--","NFW, wider range"),
                                          ("local","#007967","^-.",r"Local $\nu$")]:
            if variant=="local":
                model = response@np.sqrt(.5*(1.+np.sqrt(1.+4.*1.2e-10/bar))*bar*rad/conversion)
            else:
                row, = (t for t in samples if int(t["n"])==512 and t["variant"]==variant and
                        (float(t["D"]),float(t["ml"]),float(t["gas"]))==(distance,ml,gas))
                halo = halo_parameters(masses[0].sum(),float(row["ds"]),float(row["dc"]))
                model = response@np.sqrt(bar*rad/conversion+dm_v2(rad,*halo))
                if n==512:
                    np.testing.assert_allclose([target[0],target[-1],model[0],model[-1]],
                                               [float(row[k]) for k in ("qi","qo","vi","vo")],rtol=0.,atol=1.e-7)
            delta = target-model
            assert np.isfinite(delta).all()
            for a,v,w in zip(arc,target,model):
                out.append(dict(D=distance,ml=ml,gas=gas,n=n,variant=variant,arc=a,
                                endpoint=int(a in (40,68)),Q=v,model=w,difference=v-w))
            if n==512:
                ax.plot(arc,delta,style,color=color,label=label,lw=1.8,ms=4.5)
            print(distance,n,variant,"interior extrema",delta[1:-1].min(),delta[1:-1].max(),flush=True)
    ax.set_xlim(38,70)
    ax.set_xticks([40,48,56,64,68])
    ax.tick_params(direction="in",top=True,right=True)
    ax.set_xlabel("Angular radius (arcsec)")
    ax.axhline(0,color=".4",lw=.7,zorder=0)
    ax.text(.05,.94,f"{distance:g} Mpc,  M/L = {ml:g},  gas × {gas:.1f}",ha="left",va="top",transform=ax.transAxes)
assert len(out)==96
write("interior",out)
axs[0].set_ylabel(r"$V_{\mathrm{QUMOND}}-V_{\mathrm{model}}$  (km s$^{-1}$)")
axs[0].set_ylim(min(t["difference"] for t in out)-1.3,max(t["difference"] for t in out)+4.2)
axs[1].legend(loc="upper left",bbox_to_anchor=(.02,.87),frameon=False)
fig.subplots_adjust(left=.09,right=.985,top=.97,bottom=.14)
for ext in ("pdf","png"):
    fig.savefig("interior."+ext,dpi=140)
print("WALL_INTERIOR_VERIFIED")
