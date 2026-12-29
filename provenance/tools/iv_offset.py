"""Can a displaced spherical halo mimic the signed mode of a single companion?"""
import csv
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq, minimize_scalar

from peak_ddo154_rings import sample_planes, r
from iv_harmonics import A0, modes, verify
from ddo154_live_qumond_seed import BOX_KPC, UNIT_T, UNIT_L


def mass_table():
    """Integrate each linear density segment exactly, in the original halo units."""
    x,y = np.loadtxt("halo_density_code.dat",skiprows=1).T
    assert x[0]==0 and x[-1]*BOX_KPC>r[-1]+1 and np.all(np.diff(x)>0)
    assert np.all(y>=0)
    slope = np.diff(y)/np.diff(x)
    const = y[:-1]-slope*x[:-1]
    def integral(i,z):
        return 4*np.pi*z**3*(const[i]/3+slope[i]*z/4)
    total = np.r_[0., np.cumsum(integral(slice(None),x[1:])-integral(slice(None),x[:-1]))]
    assert np.all(np.diff(total)>0)
    def enclosed(radius):
        z = radius/BOX_KPC
        assert z.min()>0. and z.max()<x[-1]
        i = np.searchsorted(x,z)-1
        return total[i]+integral(i,z)-integral(i,x[i])
    np.testing.assert_allclose(enclosed(x[1:-1]*BOX_KPC),total[1:-1],rtol=1.e-10)
    return enclosed


def halo(v,t,enclosed):
    xy = r[:,None,None]*v
    def dipole(offset):
        pos = xy-[offset,0.]
        d = np.linalg.norm(pos,axis=-1)
        a = enclosed(d)/(d/BOX_KPC)**2*UNIT_L/UNIT_T**2/100./A0
        f = modes(pos*(a/d)[...,None],t)["dipole"]
        assert np.max(abs(f.imag))<1.e-12
        return f.real
    np.testing.assert_allclose(dipole(0.),0.,atol=1.e-14)
    np.testing.assert_allclose(dipole(.3),-dipole(-.3),atol=1.e-14)
    return dipole


def analyse(path, rows):
    planes,t,v,length,time,_,tests,dx,box,edge,_ = sample_planes(path)
    verify(t)
    scale = length/time**2/100./A0
    fields = [{k:modes(f[:,:,i]*scale,t) for k,f in planes.items()} for i in (0,1)]
    bar,q = fields
    ref = q["disc"]["mean"]
    def odd(f):
        x = f["disc_one"]["dipole"]-f["disc_pair"]["dipole"]
        assert max(abs(x.imag))<1.e-8
        return x.real
    observed = odd(q)
    newton = odd(bar)
    # Subtracting the pair removes a symmetric control. Newtonian linearity
    # gives the same signed mode from the companion alone.
    np.testing.assert_allclose(newton,bar["one"]["dipole"].real,atol=1.e-8,rtol=0)
    pos = r[:,None,None]*v-[32.,0.]
    point = .003*32**2*pos/np.linalg.norm(pos,axis=-1)[...,None]**3
    analytic = modes(point,t)["dipole"].real
    assert np.all(analytic<0.)
    assert np.max(abs((newton-analytic)/analytic))<.08
    # Compare a single displacement of the Newtonian halo with the different
    # displacement each ring would require if fitted independently.
    shift = halo(v,t,mass_table())
    norm = lambda a: float(np.sqrt(np.mean((a/ref)**2)))
    cost = lambda d:norm(newton+shift(d)-observed)
    trial = np.linspace(-.8,.8,81)
    scores = np.array([cost(d) for d in trial])
    i = int(np.argmin(scores))
    assert 0<i<len(scores)-1
    best = minimize_scalar(cost,bounds=(trial[i-1],trial[i+1]),method="bounded",options=dict(xatol=1.e-10))
    assert best.success and best.fun<=scores[i]+1.e-12
    fit = newton+shift(best.x)
    root = []
    for j in range(len(r)):
        mismatch = lambda d: newton[j]+shift(d)[j]-observed[j]
        root.append(brentq(mismatch,-.8,.8) if mismatch(-.8)*mismatch(.8)<=0 else None)
    params = dict(parent=path.name,dx_pc=dx*box*1000.,box_kpc=box,edge_kpc=edge)
    for j,radius in enumerate(r):
        rows.append(dict(**params,r_kpc=radius,reference_a0=ref[j],qumond_a0=observed[j],
                         newton_a0=newton[j],point_a0=analytic[j],offset_a0=fit[j],
                         offset_kpc=best.x,individual_kpc=root[j]))
    return dict(**params,positive_q=int(sum(observed>0)),negative_n=int(sum(newton<0)),
                rms_q=norm(observed),rms_n=norm(newton),outer_q=observed[-1]/ref[-1],
                outer_n=newton[-1]/ref[-1],outer_offset=fit[-1]/ref[-1],
                initial_rms=cost(0.),best_kpc=best.x,best_rms=best.fun,
                max_point_error=float(np.max(abs((newton-analytic)/analytic))),
                ring_shifts_kpc=root)


def draw(rows,ref):
    plt.rcParams.update({"font.size":10,"xtick.direction":"in","ytick.direction":"in",
                         "pdf.fonttype":42,"mathtext.fontset":"stix"})
    fig,axes=plt.subplots(2,1,figsize=(5.5,5.9),sharex=True,gridspec_kw={"hspace":0})
    a,b=axes
    ids=list(dict.fromkeys(row["parent"] for row in rows))
    for key,label,color,marker in [("qumond_a0","QUMOND","#165984","o"),
             ("newton_a0","Centred halo","#aa390d","s"),("offset_a0","Shifted halo","#147960","^")]:
        vals = np.array([[100*row[key]/row["reference_a0"] for row in rows if row["parent"]==i] for i in ids])
        a.fill_between(r,vals.min(0),vals.max(0),color=color,alpha=.18,lw=0.)
        a.plot(r,vals[ids.index(ref["parent"])],marker=marker,ms=3.6,color=color,label=label)
    a.set_ylabel("Signed dipole (%)")
    a.text(.04,.93,"a   One companion",transform=a.transAxes,va="top",weight="bold")
    a.legend(loc="upper left",frameon=False,ncol=3,bbox_to_anchor=(.01,.87),columnspacing=.8,
             handlelength=1.2,handletextpad=.4)
    b.set_xlabel("Radius (kpc)")
    b.set_ylabel("Halo offset (pc)")
    b.text(.04,.93,"b   Offset along the companion direction",transform=b.transAxes,
           va="top",weight="bold")
    for key in ids:
        values=[np.nan if a["individual_kpc"] is None else 1000*a["individual_kpc"]
                for a in rows if a["parent"]==key]
        best=key==ref["parent"]
        b.plot(r,values,"o-" if best else "-",color="#165984" if best else ".7",ms=3.5,
               zorder=3 if best else 1,label="Separate rings" if best else None)
    b.axhline(1000*ref["best_kpc"],color="#147960",ls="--",label="One offset")
    b.legend(loc="upper left",bbox_to_anchor=(.008,.86),frameon=False,ncol=2)
    for ax in axes:
        ax.tick_params(top=True,right=True)
        ax.axhline(0.,lw=.65,color=".6",zorder=0)
        lo,hi=ax.get_ylim()
        ax.set_ylim(lo-.05*(hi-lo),hi+.44*(hi-lo))
    for ext in ("png","pdf"):
        fig.savefig("offset."+ext,dpi=170,bbox_inches="tight")


if __name__=="__main__":
    rows=[]
    summary=[analyse(Path(p),rows) for p in sys.argv[1:]]
    assert len(summary)==5
    draw(rows,min(summary,key=lambda x:x["dx_pc"]))
    with open("offset.csv","x",newline="") as f:
        table=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        table.writeheader()
        table.writerows(rows)
    Path("offset.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
