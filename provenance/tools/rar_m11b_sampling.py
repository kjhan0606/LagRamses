"""Separate radial averaging, azimuthal selection and height at fixed source density."""
import csv
import sys
import numpy as np

sys.path.insert(0,".")
from native import SI, assign, field_at, frame, phantom, poisson, unit, write


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def window(x):
    k = np.maximum(0.,1.-x*x)
    return k*k*k


def projection(phi,name):
    def eval_ring(theta):
        rays = np.cos(theta[:,None])*e1+np.sin(theta[:,None])*e2
        plane = (rad[:,None,None]*rays).reshape(-1,3)
        v = field_at(phi,dx,plane).reshape(len(rad),len(rays),3)
        return -SI*np.mean((v*rays).sum(axis=2),axis=1)
    theta = np.arange(256)*np.pi/128.
    g = eval_ring(theta)
    np.testing.assert_allclose(g[::8],[float(t[name]) for t in ref],rtol=1.e-9)
    mean = .5*(g+eval_ring(theta+np.pi/256))
    def sample(points):
        return -SI*np.einsum("ij,ij->i",er,field_at(phi,dx,points))
    return {"ring":mean, "radial":np.interp(R,rad,mean),
            "coarse":np.interp(R,rad[::2],g[::2]),
            "planar":sample(projected), "layer":sample(pos[take])}


with np.load("cells.npz",allow_pickle=False) as data:
    gas,stars,dm = [data[k] for k in ("gas","star","dm")]
normal = frame(gas,10.)
e1 = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal,e1)
pos = gas[:,:3]
z = pos@normal
plane = pos-z[:,None]*normal
radius = np.linalg.norm(plane,axis=1)
take = (radius>5.)&(radius<13.)&(abs(z)<6.)
R,z,er,projected = radius[take],z[take],unit(plane[take]),plane[take]
m,frac = gas[take,3],gas[take,7]
ref = [r for r in read("profile") if r["halo"]=="m11b" and int(r["n"])==512 and 5<=float(r["radius"])<=13]
rad = np.arange(320,833)/64.
np.testing.assert_array_equal(rad[::8],[float(t["radius"]) for t in ref])
dx = .125
bar = poisson(assign([gas,stars],512,dx),dx,.25)
forces = {"bar":projection(bar,"bar"),
          "total":projection(bar+poisson(assign([dm],512,dx),dx,.25),"total"),
          "Q":projection(bar+poisson(phantom(bar,dx),dx),"Q")}
del bar

fixed = [t for t in read("pairs") if t["kind"]=="fixed" and t["grid"]=="512"]
assert len(fixed)==48
out = []
for t in fixed:
    b,H = float(t["b"]),float(t["H"])
    mass = m*frac if t["tracer"]=="neutral_proxy" else m
    def weights(r):
        w = mass*R*window((R-r)/b)*window(z/H)
        return w/w.sum()
    lo,hi = float(t["inner"]),float(t["outer"])
    a,c = weights(lo),weights(hi)
    data = {k:t[k] for k in ("tracer","b","H","inner","outer")}
    for name,f in forces.items():
        def delta(y,x):
            return 100.*(y/x-1.)
        ring = delta(*np.interp([hi,lo],rad,f["ring"]))
        vals = {k:delta(c@f[k],a@f[k]) for k in ("radial","planar","layer","coarse")}
        np.testing.assert_allclose(vals["layer"],float(t[name]),rtol=1.e-9,atol=1.e-10)
        out.append(dict(**data,law=name,ring=ring,**vals,radial_shift=vals["radial"]-ring,
                        azimuth_shift=vals["planar"]-vals["radial"],height_shift=vals["layer"]-vals["planar"]))
write("sampling",out)
print("maximum interpolation change in percentage points",max(abs(t["coarse"]-t["radial"]) for t in out))

pairs = read("pairs")
census = read("census")
laws = ("bar","Q","total","rotation","steady","short","wide","quad")
def summary(tag,rows):
    def limits(k):
        x = [float(t[k]) for t in rows]
        return f"{k} {min(x):.5f} to {max(x):.5f}"
    print(tag,len(rows)," ".join(limits(k) for k in (*laws,"sep","eff_sep","overlap","neff")))
    print("opposite, centre and effective cuts",sum(float(t["Q"])>0>float(t["total"]) for t in rows),
          sum(float(t["sep"])>=2 for t in rows),sum(float(t["eff_sep"])>=2 for t in rows))
for kind in ("fixed","equal"):
    for tag,grids in (("fine",["512"]),("five_grids",["256","384","512","amr8","amr9"])):
        rows = [t for t in pairs if t["grid"] in grids and t["kind"]==kind]
        summary(kind+" "+tag,rows)
        if kind=="fixed":
            for a,d in (("7.75","9.75"),("7.75","10.25"),("8.25","10.25")):
                summary(a+" "+d,[t for t in rows if t["inner"]==a and t["outer"]==d])
for grid in ("256","384","512","amr8","amr9","cell8","cell9"):
    x = [t for t in census if t["grid"]==grid]
    primary = [t for t in x if t["tracer"]=="all" and t["b"]=="1.5" and t["H"]=="6.0"]
    assert len(primary)==1
    print(grid,"count, primary roots and minimum (%)",sum(int(t["roots"]) for t in x),
          primary[0]["roots"],float(primary[0]["low"])*100)
def table(grid):
    return {tuple(t[k] for k in ("tracer","b","H","inner","outer")):t
            for t in pairs if t["kind"]=="fixed" and t["grid"]==grid}
for lev in (8,9):
    amr,cell,fine = table(f"amr{lev}"),table(f"cell{lev}"),table("512")
    assert len(fine)==48 and amr.keys()==cell.keys()==fine.keys()
    for name,A,B in (("mesh",amr,cell),("sampling",cell,fine),("joint",amr,fine)):
        for k in ("bar","Q","total"):
            print(lev,name,k,max(abs(float(A[j][k])-float(B[j][k])) for j in A))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"axes.spines.top":True,
                     "xtick.direction":"in","ytick.direction":"in"})
fig,(ax,bx) = plt.subplots(1,2,figsize=(8.2,3.75))
fig.subplots_adjust(left=.085,bottom=.165,top=.976,right=.98,wspace=.32)
def primary(t):
    return t["grid"]=="512" and t["tracer"]=="all" and t["H"]=="6.0"
rows = sorted([t for t in fixed if primary(t) and t["inner"]=="8.25"],key=lambda t:float(t["b"]))
radii = [float(t["b"]) for t in rows]
assert radii==[.5,1.,1.5,2.]
for a in (ax,bx):
    a.axhline(0,color="0.7",lw=.9,zorder=0)
    a.set(xlim=(.38,2.12),xticks=radii,xlabel="Radial half-width (kpc)")
    a.tick_params(top=True,right=True)
    a.axvline(1.5,ls=":",color="0.78",lw=1,zorder=0)
for k,name,c,s,l in (("Q","QUMOND","#b74914","o","-"),("bar","Baryons","#62656a","s","-"),
                     ("total","Baryons + DM","#145d94","D","-"),("short","Gas momentum","#138474","x","--")):
    ax.plot(radii,[float(t[k]) for t in rows],l,marker=s,ms=5,lw=1.4,label=name,color=c)
ax.set(ylim=(-19,13),ylabel="Outer / inner acceleration − 1 (%)")
ax.text(.05,.95,"(a)  8.25 to 10.25 kpc",va="top",transform=ax.transAxes)
ax.legend(loc="center",bbox_to_anchor=(.51,.32),frameon=False,ncol=2,handlelength=1.4,
          columnspacing=1.,handletextpad=.45)
for tracer,tag,c,s in (("all","All gas","#4c4083","o"),("neutral_proxy","Neutral fraction","#128375","s")):
    x = sorted([t for t in census if t["grid"]=="512" and t["H"]=="6.0" and t["tracer"]==tracer],
               key=lambda t:float(t["b"]))
    y = [float(t["low"])*100 for t in x]
    assert all(float(t["high"])>0 for t in x)
    bx.plot(radii,y,marker=s,label=tag,color=c,lw=1.4,ms=5)
bx.set(ylim=(-1.3,1.08),ylabel=r"Minimum $g_{\rm bar,in}/g_{\rm bar,out}-1$ (%)")
bx.text(.05,.95,"(b)  Search from 7.75 to 9 kpc",va="top",transform=bx.transAxes)
bx.legend(loc="upper left",bbox_to_anchor=(.012,.89),frameon=False,handlelength=1.4)
bx.text(.96,.065,"Crossing possible",ha="right",transform=bx.transAxes,color="0.3")
for ext in ("pdf","png"):
    fig.savefig("contrast."+ext,dpi=165)
print("M11B_SAMPLING_VERIFIED")
