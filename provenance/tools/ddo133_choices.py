"""Disentangle map choices and restore velocity amplitude for DDO 133."""
from pathlib import Path
import csv
import sys

import numpy as np
from ddo133_precision import (FAMILIES, GROUPS, MESHES, R, selection, load_fields, predict,
                               source_id, write_csv, check_and_project, verify_choices,
                               least, precision)
from ddo133_joint import closest, label

AXES = ("centre", "angle", "light", "gas")
LEVELS = ("fixed", "light", "gas", "angle", "centre", "free")
TARGET = "110_143_165"


def permitted(q,h,mode):
    """Vary only the indicated coordinate between the two sources."""
    if mode not in LEVELS:
        raise ValueError("Unknown conditioning")
    if mode=="free":
        return np.ones((len(q),len(h)),dtype=bool)
    return np.array([[all(a==b or mode==choice for a,b,choice in zip(u,v,AXES,strict=True))
                      for v in h] for u in q])


def variants(v, log_radius):
    x = log_radius-log_radius.mean()
    relative = v-v.mean(axis=1,keepdims=True)
    residual = relative - (relative@x)[:,None]*x[None,:]/(x@x)
    return {"full":v,"normalized":relative,"shape":residual}


def read_rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def run(folder, array, joint, check, out):
    curves = predict(load_fields(folder,array))
    keys = list(curves)
    verify_choices(curves,np.genfromtxt(joint/"models.csv", names=True, delimiter=",",
                                        dtype=None, encoding="utf-8"))
    prev = {(r["group"],r["halo"],r["centre"],r["order"],r["mesh"]):float(r["d_dex"])
            for r in read_rows(check/"precision.csv") if r["statistic"]=="mean"}
    vectors = np.load(joint/"vectors.npz")
    shifts, speeds = [], []
    for group,cut in GROUPS.items():
        idx = selection(*cut)
        use,_,_,v = check_and_project(group,idx,vectors,curves)
        for mesh in MESHES:
            models = variants(v[mesh][:,0],np.log(R[use]))
            for centre in ("both","iorio","p3"):
                for halo in FAMILIES:
                    key = dict(group=group,mesh=mesh,centre=centre,halo=halo)
                    q,h = [np.array([i for i,n in enumerate(keys) if n[0]==name
                                     and centre in ("both",n[1][0])]) for name in ("qumond",halo)]
                    sources = [[keys[i][1] for i in ids] for ids in (q,h)]
                    qb,hb = (vectors[group+"_"+mesh][k,0] for k in (q,h))
                    for mode in LEVELS:
                        if centre!="both" and mode=="centre":
                            continue
                        allow = permitted(*sources,mode)
                        i,j,peak,delta,_ = closest(qb,hb,allow)
                        if group=="outer":
                            diff = (qb[:,None]-hb[None,:])[allow]
                            for k,ix in enumerate(idx):
                                shifts.append(dict(**key,mode=mode,pairs=int(allow.sum()),radii=label(ix),
                                                   low_dex=diff[:,k].min(),high_dex=diff[:,k].max(),
                                                   positive=(diff[:,k]>0).sum(),joint_dex=abs(delta[peak]),
                                                   q_at_joint=q[i],h_at_joint=h[j]))
                        if mode not in ("fixed","free"):
                            continue
                        order = "matched" if mode=="fixed" else "independent"
                        for tag,y in models.items():
                            ic,jc,d = least(y[q],y[h],allow)
                            qi,hi = q[ic],h[jc]
                            if tag=="shape":
                                np.testing.assert_allclose(d,prev[group,halo,centre,order,mesh],
                                                           rtol=1.e-10,atol=1.e-13)
                            speeds.append(dict(**key,mode=mode,measure=tag,q_id=qi,h_id=hi,d_dex=d,
                                               **precision(d),q_choice=source_id(keys[qi][1]),
                                               h_choice=source_id(keys[hi][1]),
                                               stellar_offset=keys[hi][2],concentration_offset=keys[hi][3]))
    vectors.close()
    if len(shifts)!=384 or len(speeds)!=216:
        raise ValueError("Incomplete decomposition")
    out.mkdir()
    write_csv(out/"choices.csv",shifts)
    write_csv(out/"speeds.csv",speeds)
    display(shifts,out)


def display(rows,out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    plt.rcParams.update({"font.family":"STIXGeneral","mathtext.fontset":"stix",
                         "font.size":11,"axes.labelsize":11,"pdf.fonttype":42})
    fig,ax = plt.subplots(1,2,figsize=(6.29,3.01),sharex=True,sharey=True)
    fig.subplots_adjust(left=.204,right=.974,bottom=.224,top=.985,wspace=0)
    selected = [r for r in rows if r["centre"]=="both" and r["radii"]==TARGET]
    xmin = min(r["low_dex"] for r in selected)*1000
    xmax = max(r["high_dex"] for r in selected)*1000
    margin = (xmax-xmin)*.10
    for axis,model,color in zip(ax,FAMILIES,("#116888","#a8431c")):
        axis.set_xlim(xmin-margin,xmax+margin)
        axis.set_ylim(-.58,6.49)
        axis.axvline(0,lw=.85,color=".45",ls=(0,(3,2)),ymax=.88)
        axis.xaxis.set_major_locator(MaxNLocator(5,prune="both"))
        axis.text(.5,.933,model.upper(),color=color,ha="center",va="center",
                  transform=axis.transAxes,fontweight="bold")
        for k,mode in enumerate(LEVELS):
            part = [r for r in selected if r["mode"]==mode and r["halo"]==model]
            assert len(part)==3
            x = [min(r["low_dex"] for r in part)*1000,max(r["high_dex"] for r in part)*1000]
            y = 5-k
            axis.plot(x,[y,y],color=color,lw=1.8,marker="o",ms=4.3)
        axis.set_yticks(np.arange(5,-1,-1),["All shared","Outer light","H I map","Disc angle","Centre","All free"])
        axis.tick_params(direction="in",right=True,top=True,labelsize=10)
    fig.text(.59,.061,r"$10^3 (B_{\rm Q}-B_{\rm H})$  (dex)",ha="center")
    fig.savefig(out/"ddo133_bends.pdf",metadata={"CreationDate":None,"ModDate":None})
    fig.savefig(out/"ddo133_bends.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),*(Path(a) for a in sys.argv[3:]))
