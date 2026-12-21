"""Trace a change in ring response back to emission at different true radii."""
import csv
import sys
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter
import matplotlib.pyplot as plt

sys.path.insert(0, ".")
from native import SI, frame, unit, write


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


old = {(int(t["angle"]),float(t["beam"]),t["method"]):t for t in read("views") if t["host"]=="m11b"}
assert len(old)==32
with np.load("particles.npz") as src:
    gas = src["gas"]
normal = frame(gas,10.)
e1 = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal,e1)
xyz = gas[:,:3]
R = np.hypot(xyz@e1,xyz@e2)
direction = read("direction")
group = np.searchsorted([float(t["end"]) for t in direction[:-1]],R,side="right")
shift = np.array([float(t["change"]) for t in direction])[group]
m = gas[:,3]*gas[:,7]
speed = {}
for sign in (-1,1):
    table = [t for t in read("profiles") if int(t["n"])==512 and int(t["sign"])==sign]
    r = np.array([float(t["r"]) for t in table])
    np.testing.assert_allclose(r,np.arange(1,161)/8)
    for key in ("Q","total"):
        v = np.sqrt(np.array([float(t[key]) for t in table])*r/SI)
        speed[sign,key] = np.interp(R,np.r_[0.,r],np.r_[0.,v])
c,s = np.cos(np.pi/3),np.sin(np.pi/3)
centres = np.array([8.25,10.25])
bands = np.abs(R[None,:]-centres[:,None])
cuts = np.array([.25,.5,1.,2.])
zone = np.searchsorted(cuts,bands,side="right")
views, parts, summary = [], [], []
for dx in (.1,.05):
    n = round(44/dx)
    sky = []
    for deg in range(0,360,45):
        pa = np.deg2rad(deg)
        X = e1*np.cos(pa)+e2*np.sin(pa)
        Y = np.cross(normal,X)
        x,y = xyz@X,xyz@(c*Y-s*normal)
        i,j = [np.floor(t/dx+n/2).astype(int) for t in (x,y)]
        assert min(i.min(),j.min())>=0 and max(i.max(),j.max())<n
        sky.append((deg,i,j,s*x/np.maximum(R,1.e-12)))
    axis = (np.arange(n)-(n-1)/2)*dx
    radius = np.hypot(axis[:,None],axis[None,:]/c)
    f = s*axis[:,None]/radius
    region = (np.abs(radius[None,:,:]-centres[:,None,None])<.25).astype(float)
    raw = np.stack([region*f,region*f*f])
    for beam in np.arange(21)/8:
        sigma = beam/(2.354820045*dx)
        k1,k2 = gaussian_filter(raw,(0.,0.,sigma,sigma),mode="constant",truncate=4.) if beam else raw
        for deg,i,j,projection in sky:
            a = k1[:,i,j]*(m*projection)
            b = k2[:,i,j]*m
            for method in ("fixed","changed"):
                row = dict(pixel=dx,beam=beam,angle=deg,method=method)
                for model in ("Q","total"):
                    fitted = []
                    for sign,label in ((-1,"minus"),(1,"plus")):
                        w = 1+shift*sign if method=="changed" else 1.
                        fit = (a@(speed[sign,model]*w))/(b*w).sum(axis=1)
                        assert min(fit)>0
                        if dx==.1 and beam in (1,2):
                            oldrow = old[deg,beam,method]
                            np.testing.assert_allclose(fit,[float(oldrow[model+"_"+label+"_v"+k]) for k in ("1","2")],
                                                       atol=1.e-7,rtol=0.)
                        fitted.append(fit)
                    lo,hi = fitted
                    change = 2*np.log10(hi/lo)
                    row[model] = change[1]-change[0]
                    if method=="fixed" and beam in (0.,1.,2.):
                        delta = (a*(speed[1,model]-speed[-1,model]))/b.sum(axis=1)[:,None]
                        np.testing.assert_allclose(delta.sum(axis=1),hi-lo,atol=1.e-9,rtol=0.)
                        delta *= np.divide(change,hi-lo,out=2/lo/np.log(10.),where=hi!=lo)[:,None]
                        terms = np.array([np.bincount(z,weights=d,minlength=5)
                                          for z,d in zip(zone,delta,strict=True)])
                        np.testing.assert_allclose(terms.sum(axis=1),change,atol=1.e-10,rtol=0)
                        for k,edge in enumerate([0.,*cuts]):
                            parts.append(dict(pixel=dx,beam=beam,angle=deg,model=model,lower=edge,
                                              inner=terms[0,k],outer=terms[1,k],
                                              response=terms[1,k]-terms[0,k]))
                row["difference"] = row["Q"]-row["total"]
                views.append(row)
        print(dx,beam,flush=True)
        for method in ("fixed","changed"):
            sample = [t for t in views if t["method"]==method and t["beam"]==beam and t["pixel"]==dx]
            assert len(sample)==8
            line = dict(pixel=dx,beam=beam,method=method)
            for k in ("Q","total","difference"):
                vals = [v[k] for v in sample]
                line[k],line[k+"_lo"],line[k+"_hi"] = np.quantile(vals,[.5,0.,1.])
                line[k+"_pos"] = sum(v>0 for v in vals)
            summary.append(line)
write("scan",views)
write("summary",summary)
write("parts",parts)
allocation = []
for dx in (.1,.05):
    for beam in (0.,1.,2.):
        for edge in (0.,.25,.5,1.,2.):
            terms = {}
            for k in ("Q","total"):
                values = [t["response"] for t in parts if t["pixel"]==dx and t["beam"]==beam
                          and t["lower"]==edge and t["model"]==k]
                assert len(values)==8
                terms[k] = np.mean(values)
            allocation.append(dict(pixel=dx,beam=beam,lower=edge,**terms,difference=terms["Q"]-terms["total"]))
        group = [t["difference"] for t in views if t["method"]=="fixed" and t["pixel"]==dx and t["beam"]==beam]
        np.testing.assert_allclose(sum(t["difference"] for t in allocation[-5:]),np.mean(group),atol=1.e-10)
write("mean",allocation)
plt.rcParams.update({"font.size":10.5,"pdf.fonttype":42})
fig,axes = plt.subplots(1,2,figsize=(8.6,3.9),sharex=True,sharey=True)
bounds = [t[k]*1000 for t in summary for k in ("difference_lo","difference_hi")]
span = max(bounds)-min(bounds)
for col, method in enumerate(("fixed","changed")):
    ax = axes[col]
    ax.axhline(0,color=".5",lw=.8)
    ax.text(.04,.96,("Fixed brightness","Varying brightness")[col],
            transform=ax.transAxes,va="top")
    for dx, color, line in ((.1,"#0d6291","-"),(.05,"#ba4d14","--")):
        data = [t for t in summary if t["method"]==method and t["pixel"]==dx]
        x = [t["beam"] for t in data]
        if dx==.1:
            ax.fill_between(x,[1000*t["difference_lo"] for t in data],
                           [1000*t["difference_hi"] for t in data],color=color,alpha=.18,lw=0)
        ax.plot(x,[1000*t["difference"] for t in data],line,c=color,lw=1.7,label=f"{int(dx*1000)} pc")
    ax.set(xlabel="Beam FWHM (kpc)",xlim=(-.08,2.6),xticks=np.arange(6)/2,
           ylim=(min(bounds)-.1*span,max(bounds)+.36*span))
    ax.tick_params(direction="in",top=True,right=True)
    ax.legend(loc="upper right",bbox_to_anchor=(1.,.91),frameon=False,ncol=2,columnspacing=1.)
axes[0].set_ylabel(r"$S_{\rm Q}-S_{\rm halo}$ ($10^{-3}$ dex)")
fig.subplots_adjust(left=.11,right=.985,bottom=.16,top=.975,wspace=0)
for ext in ("png","pdf"):
    fig.savefig("beam."+ext,dpi=155)
print("BEAM_RESPONSE_VERIFIED")
