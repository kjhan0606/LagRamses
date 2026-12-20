"""Continuous halo fits to synthetic QUMOND speeds with the original angular response."""
from itertools import product
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares, brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rar_outer_speed import (read, write, angles, conversion, models, grids, halo_parameters, dm_v2, geometries)

fields = read(Path("fields.csv"))
predict = read(Path("predictions.csv"))
out, checks, display = [], [], {}
scale_offsets = np.array([.15,.11])
starts = np.array(list(product((-1.,0.,1.),repeat=2)))
unit = np.eye(len(angles))


def rms(diff):
    return np.sqrt(np.mean(diff**2))


def fit(residual):
    runs = [least_squares(residual,x,bounds=(-1.,1.),ftol=1.e-11,xtol=1.e-11,gtol=1.e-11)
            for x in starts]
    assert all(opt.success for opt in runs)
    best = min(runs,key=lambda opt:opt.cost)
    assert all(np.linalg.norm(residual(best.x)) <= np.linalg.norm(residual(x))+1.e-6 for x in starts)
    return best.x


for galaxy,frame,D,sm,hm,r,phase,pairs,window,sx,hx,scale in geometries():
    mstar = sm.sum()
    interp = np.array([np.interp(phase,np.r_[0.,angles],np.r_[0.,v]) for v in unit])
    for n,box in grids:
        def selected(row):
            return row["galaxy"]==galaxy and row["frame"]==frame and int(row["n"])==n
        tab = [row for row in fields if selected(row)]
        def col(key):
            return np.array([float(row[key]) for row in tab])
        np.testing.assert_array_equal(col("arc"),angles)
        np.testing.assert_allclose(col("kpc"),r)
        bar = col("bar")*r/conversion
        q = np.sqrt(col("Q")*r/conversion)
        rar = np.sqrt(col("RAR")*r/conversion)
        def law(x):
            return np.sqrt(bar+dm_v2(r,*halo_parameters(mstar,*(scale_offsets*x))))
        templates = np.stack([law(x) for x in starts])
        np.testing.assert_allclose(templates[4]**2,col("NFW")*r/conversion,rtol=1.e-11)
        for mode in ("intrinsic","beam"):
            windows = [unit[np.searchsorted(angles,key)] if mode=="intrinsic"
                       else np.stack([w for w,_ in resp])@interp.T
                       for key,resp in zip(pairs,window,strict=True)]
            for k,(a,b) in enumerate(pairs):
                ref = [row for row in predict if selected(row) and row["mode"]==mode
                       and (int(row["a"]),int(row["b"]))==(a,b)]
                assert [(t["model"],float(t["ds"]),float(t["dc"])) for t in ref]==models
                vel = np.vstack([q,rar,templates])@windows[k].T
                old = np.array([[float(row[j]) for j in ("vi","vo")] for row in ref])
                np.testing.assert_allclose(vel,old,rtol=0.,atol=1.e-8)
                checks.append(np.abs(vel-old).max())
            response = windows[0]
            target = response@q
            def absolute(x):
                return target-response@law(x)
            def shape(x):
                v = response@law(x)
                return target[1]-v[1]*target[0]/v[0]
            fixed = fit(absolute)
            trial = [shape(x) for x in starts]
            l,h = starts[np.argmin(trial)],starts[np.argmax(trial)]
            if min(trial)<=0<=max(trial):
                ratio = l+brentq(lambda t:shape(l+t*(h-l)),0.,1.)*(h-l)
                assert abs(shape(ratio))<1.e-7
            else:
                ratio = fit(lambda x:np.array([shape(x)]))
            if n==512 and frame=="HI" and mode=="beam":
                display[galaxy] = (q,rar,templates,law(fixed),pairs[0])
            for method,x in [("nominal",starts[4]),("absolute",fixed),("normalized",ratio)]:
                curve = law(x)
                p = response@curve
                factor = target[0]/p[0] if method=="normalized" else 1.
                ds,dc = x*scale_offsets
                m200,_,c200 = halo_parameters(mstar,ds,dc)
                for k,(a,b) in enumerate(pairs):
                    obs = windows[k]@q
                    model = windows[k]@curve*factor
                    delta = obs-model
                    row = dict(galaxy=galaxy,frame=frame,n=n,box=box,D=D,mode=mode,method=method,
                               primary=int(k==0),a=a,b=b,ds=ds,dc=dc,m200=m200,c200=c200,factor=factor,
                               qi=obs[0],qo=obs[1],vi=model[0],vo=model[1],di=delta[0],do=delta[1],rms=rms(delta))
                    assert np.isfinite([*obs,*model,rms(delta)]).all()
                    out.append(row)
assert len(out)==144 and len(checks)*len(models)==528
write("fits",out)
print("Replayed 528 velocity pairs, maximum absolute error (km/s)",max(checks))
for name in ("NGC5105","NGC4897"):
    for method in ("nominal","absolute","normalized"):
        rows = [t for t in out if t["primary"] and t["galaxy"]==name and t["mode"]=="beam" and t["method"]==method]
        assert len(rows)==6
        print(name,method,*[(k,round(min(t[k] for t in rows),4),round(max(t[k] for t in rows),4))
                           for k in ("di","do","rms","factor")])
fig,axs = plt.subplots(1,2,figsize=(9.6,4.3),sharey=True,gridspec_kw={"wspace":0})
for ax,name in zip(axs,("NGC5105","NGC4897")):
    q,rar,templates,best,primary = display[name]
    diff = q-templates
    ax.fill_between(angles,diff.min(axis=0),diff.max(axis=0),color="#b1cbdc",alpha=.52,label="Nine NFW templates")
    ax.plot(angles,diff[4],color="#204661",lw=2,label="Nominal NFW")
    ax.plot(angles,q-best,color="#bd480f",lw=2,ls="--",label="Fitted NFW")
    ax.plot(angles,q-rar,color="#007967",lw=1.7,ls="-.",label="Empirical RAR")
    ax.axhline(0,color=".2",lw=.8,zorder=1)
    for x in primary:
        ax.axvline(x,color=".3",ls=":",lw=1)
    ax.set_xlim(19,91)
    ax.set_xticks(np.arange(25,91,10))
    ax.tick_params(direction="in",top=True,right=True,labelleft=True if ax==axs[0] else False)
    ax.set_xlabel("Angular radius (arcsec)")
    ax.text(.045,.94,name.replace("NGC","NGC "),ha="left",va="top",transform=ax.transAxes)
axs[0].set_ylabel(r"$V_{\mathrm{QUMOND}}-V_{\mathrm{model}}$  (km s$^{-1}$)")
mask = (angles>=19)&(angles<=91)
y = np.hstack([(q-np.vstack((t,b,rr)))[:,mask].ravel() for q,rr,t,b,_ in display.values()])
span = np.ptp(y)
axs[0].set_ylim(y.min()-.30*span,y.max()+.18*span)
axs[1].legend(loc="lower center",ncol=2,frameon=False,columnspacing=.9,handlelength=1.9)
fig.subplots_adjust(left=.09,right=.985,top=.97,bottom=.14)
for ext in ("pdf","png"):
    fig.savefig("fit."+ext,dpi=140)
print("WALL_FIT_VERIFIED")
