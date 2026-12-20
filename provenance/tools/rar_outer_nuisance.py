"""How mass uncertainties affect the NGC 5105 velocity comparison."""
from itertools import product
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from rar_outer_speed import (geometries, deposit, gravity, angles, conversion, dm_v2,
                             halo_parameters, read, write)
from matplotlib import pyplot as plt

source = read(Path("fits.csv"))
out = []
scale = np.array([.15,.11])
starts = np.array([[0.,0.],[-1.,-1.],[-1.,1.],[1.,-1.],[1.,1.]])
galaxy,frame,D,sm,hm,r,phase,pairs,window,sx,hx,angular = next(
    t for t in geometries() if t[0]=="NGC5105" and t[1]=="HI")
assert D==47.2 and pairs==[(40,68)]
response = np.stack([w for w,_ in window[0]])@np.array([
    np.interp(phase,np.r_[0.,angles],np.r_[0.,v]) for v in np.eye(len(angles))]).T
scenarios = list(product((47.2,56.7),(.5,.3,.7),(1.,.8,1.2)))
reference = {}


def solve(target,law,width):
    def err(x):
        return target-law(scale*width*x)
    solutions = [least_squares(err,s,bounds=(-1.,1.),ftol=1.e-10,xtol=1.e-10,gtol=1.e-10) for s in starts]
    opt = min(solutions,key=lambda sol:sol.cost)
    assert opt.success and opt.cost<=min(np.sum(err(s)**2)/2 for s in starts)+1.e-7
    return opt.x*scale*width


def evaluate(n,key):
    distance,ml,gas = key
    d = distance/D
    box = 128.*d
    rad = r*d
    masses = sm*d**2*ml/.5,hm*d**2*gas
    planes = [deposit(xy*angular*d,m,n,box) for xy,m in zip((sx,hx),masses)]
    bar,q = gravity(n,box,planes,rad)
    assert np.all(bar>0) and np.all(q>0)
    predicted = response@np.sqrt(q*rad/conversion)
    local = response@np.sqrt(.5*(1.+np.sqrt(1.+4.*1.2e-10/bar))*bar*rad/conversion)
    if ml==.5 and gas==1.:
        reference[n,distance] = predicted
    for variant,width in [("shared",1),("wide",3),("different",1),("fixed_light",1)]:
        target = reference[n,distance] if variant=="different" else predicted
        mass = sm.sum()*d**2 if variant=="fixed_light" else masses[0].sum()
        def model(x):
            return response@np.sqrt(bar*rad/conversion+dm_v2(rad,*halo_parameters(mass,*x)))
        best = solve(target,model,width)
        vel = model(best)
        residual = target-vel
        rms = np.linalg.norm(residual)/np.sqrt(2.)
        halo,_,concentration = halo_parameters(mass,*best)
        assert np.isfinite(rms)
        if key==scenarios[0] and variant=="shared":
            row, = (t for t in source if t["galaxy"]==galaxy and t["frame"]==frame and int(t["n"])==n
                    and t["mode"]=="beam" and t["method"]=="absolute" and t["primary"]=="1")
            np.testing.assert_allclose([*predicted,*vel],[float(row[k]) for k in ("qi","qo","vi","vo")],atol=1.e-5,rtol=0.)
        out.append(dict(n=n,D=distance,ml=ml,gas=gas,variant=variant,ds=best[0],dc=best[1],
                        m200=halo,c200=concentration,qi=target[0],qo=target[1],vi=vel[0],vo=vel[1],
                        di=residual[0],do=residual[1],rms=rms,field_i=predicted[0]-local[0],
                        field_o=predicted[1]-local[1],field_shape=predicted[1]-local[1]*predicted[0]/local[0]))
    print(n,key,flush=True)


for scenario in scenarios:
    evaluate(256,scenario)
assert len(out)==72
selected = {scenarios[0],scenarios[9]}
for variant in ("shared","different","fixed_light"):
    low = min((v for v in out if v["variant"]==variant),key=lambda t:t["rms"])
    selected.add((low["D"],low["ml"],low["gas"]))
for key in scenarios:
    if key in selected:
        evaluate(512,key)
write("sensitivity",out)
for variant in ("shared","wide","different","fixed_light"):
    rows = [t for t in out if t["n"]==256 and t["variant"]==variant]
    print(variant,"RMS",min(t["rms"] for t in rows),max(t["rms"] for t in rows),
          "outer",min(t["do"] for t in rows),max(t["do"] for t in rows))
fig,axs = plt.subplots(1,2,figsize=(9.6,4.3),sharey=True,gridspec_kw={"wspace":0})
series = [("shared","Same masses","#23476c","o"),("different","Vary NFW disc","#b6450f","s"),
          ("wide","Wider halo range","#007967","^")]
for ax,d in zip(axs,(47.2,56.7)):
    for j,(variant,label,color,marker) in enumerate(series):
        for i,ml in enumerate((.3,.5,.7)):
            points = [t for t in out if t["D"]==d and t["ml"]==ml and t["variant"]==variant and t["n"]==256]
            assert len(points)==3
            x = ml+.035*(j-1)
            values = [t["rms"] for t in points]
            ax.plot([x,x],[min(values),max(values)],lw=2,color=color)
            ax.plot(x,next(t["rms"] for t in points if t["gas"]==1.),marker,color=color,
                    label=label if i==0 else None,ms=6)
    ax.set_xticks([.3,.5,.7])
    ax.set_xlabel(r"Stellar $M/L$ (solar units)")
    ax.set_xlim(.20,.80)
    ax.tick_params(direction="in",top=True,right=True)
    ax.text(.05,.94,f"NGC 5105   {d:g} Mpc",ha="left",va="top",transform=ax.transAxes)
axs[0].set_ylabel(r"RMS speed difference (km s$^{-1}$)")
peak = max(t["rms"] for t in out)
axs[0].set_ylim(-.06*peak,1.55*peak)
axs[1].legend(loc="upper left",bbox_to_anchor=(.02,.88),frameon=False)
fig.subplots_adjust(left=.09,right=.985,top=.97,bottom=.14)
for ext in ("pdf","png"):
    fig.savefig("mass."+ext,dpi=140)
print("WALL_SENSITIVITY_VERIFIED")
