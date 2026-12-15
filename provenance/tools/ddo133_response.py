"""Sensitivity of DDO 133 model differences to stellar mass and angular resolution."""
from itertools import product
from pathlib import Path
import sys

import numpy as np

from ddo133_choices import TARGET, read_rows, variants
from ddo133_joint import FAMILIES, GROUPS, selection, label, closest, source_id
from ddo133_precision import least, precision, transform
from ddo133_velocity import (ML, CASES, LIGHTS, GASES, MESHES, ANCHORS, ALL, TYPES, OUTER,
                             RADII, OFFSETS, write_csv)

TRIP = selection(*GROUPS["outer"])
PEAK = [label(index) for index in TRIP].index(TARGET)
R = RADII[OUTER]
SOURCES = [(ml, origin, pa, light, gas)
           for ml,(origin,pa),light,gas in product(ML,CASES,LIGHTS,GASES)]
COLUMNS = dict(nfw=slice(1,10),dc14=slice(10,19))


def bend(v):
    """Logarithmic curvature of V1^2/R. Each invalid model is omitted as a whole."""
    if v.shape[-1]!=len(R) or np.isinf(v).any():
        raise ValueError("Unexpected speed array")
    finite = np.isfinite(v)
    if np.any(finite.any(axis=-1)!=finite.all(axis=-1)) or (v[finite]<=0).any():
        raise ValueError("Expected positive speeds or a missing model")
    lo,mid,hi = (TRIP-OUTER[0]).T
    t = np.log(R[mid]/R[lo])/np.log(R[hi]/R[lo])
    a = 2*np.log10(v)
    return a[...,mid]-a[...,lo]-t*(a[...,hi]-a[...,lo])


def changes(v, b, other, alternate):
    """Maximum deviations among common pairs. Omitted pairs cannot support a sign claim."""
    valid = np.isfinite(b+alternate).all(axis=-1)
    if not valid.any():
        return dict(common=0, speed_kms=None, bend_dex=None, target_dex=None,
                    pair_change_dex=None, pair_flips=None)
    a,c = (z[:,0:1,:]-z[:,1:,:] for z in (b,alternate))
    usable = valid[:,0:1]&valid[:,1:]
    def peak(values):
        return np.max(np.abs(values)) if len(values) else None
    return dict(common=int(usable.sum()),speed_kms=peak((v-other)[valid]),
                bend_dex=peak((b-alternate)[valid]),target_dex=peak((a-c)[usable][:,PEAK]),
                pair_change_dex=peak((a-c)[usable]),
                pair_flips=int(((a[usable][:,PEAK]>0)!=(c[usable][:,PEAK]>0)).sum()))


def extrema(delta, point, nominal, ids):
    """Same map, geometry and offset in every paired contrast."""
    selected = delta[...,PEAK]
    valid = np.isfinite(selected)
    if valid.sum()==0:
        raise ValueError("No eligible paired comparison")
    q,j = np.unravel_index(np.nanargmin(selected),selected.shape)
    diff = delta[valid]
    pair = np.max(abs(diff),axis=-1).argmin()
    def reversals(ref):
        y = ref[...,PEAK]
        common = valid & np.isfinite(y)
        return int(common.sum()), int(((selected>0)!=(y>0))[common].sum())
    p_total,p_flips = reversals(point)
    m_total,m_flips = reversals(nominal)
    return dict(attempted=valid.size, pairs=int(valid.sum()),positive=int((selected>0).sum()),
                low_dex=np.min(diff[:,PEAK]), high_dex=np.max(diff[:,PEAK]),
                low_source=source_id(SOURCES[ids[q]]), ds=OFFSETS[j][0], dc=OFFSETS[j][1],
                joint_dex=np.max(abs(diff[pair])),beam_common=p_total,beam_flips=p_flips,
                mass_common=m_total,mass_flips=m_flips)


def data(root, job):
    witnesses = []
    tables = []
    for n,(origin,pa) in enumerate(CASES):
        folder = root/f"ddo133_velocity_{job}_{n}"/"products"
        profiles = read_rows(folder/"profiles.csv")
        expected = [("qumond",0.,0.)]+[(model,s,c) for model in FAMILIES for s,c in OFFSETS]
        if [(r["model"],float(r["stellar"]),float(r["concentration"])) for r in profiles]!=expected:
            raise ValueError("Incorrect halo ordering")
        records = read_rows(folder/"checks.csv")
        if len(records)!=60 or any((r["origin"],int(r["pa"]))!=(origin,pa) for r in records):
            raise ValueError("Incorrect geometry")
        witnesses.extend(read_rows(folder/"leakage.csv"))
        with np.load(folder/"speeds.npz") as z:
            tables.append(dict(z))
    def get(mesh,anchor):
        values = np.stack([tables[CASES.index((o,p))][f"{ML.index(ml)}_{l}_{g}_{mesh}_{anchor}"]
                           for ml,o,p,l,g in SOURCES])
        if values.shape!=(48,6,8,19,6) or not np.isfinite(values[:,:,:5]).all():
            raise ValueError("Missing primary projections")
        return values
    pack = {(m,a):get(m,a) for m in MESHES for a in ANCHORS}
    for m in MESHES:
        u,t = (pack[m,a] for a in ANCHORS)
        np.testing.assert_array_equal(u[:16],t[:16])
        np.testing.assert_array_equal(u[:,:,:,0],t[:,:,:,0])
    return pack,witnesses


def benchmark(pack,joint):
    saved = read_rows(joint/"models.csv")
    sources = [source_id(s[1:]) for s in SOURCES[:16] for _ in range(19)]
    if [r["source"] for r in saved]!=sources:
        raise ValueError("Incorrect source order")
    checked = []
    with np.load(joint/"vectors.npz") as ref:
        np.testing.assert_array_equal(ref["outer_indices"], TRIP)
        for mesh in MESHES:
            v = pack[mesh,"assigned"][:16,ALL.index("point"),TYPES.index("azimuth64")]
            a = bend(v).reshape(-1,len(TRIP))
            old = ref["outer_"+mesh][:,0]
            np.testing.assert_allclose(a,old,atol=1.e-12,rtol=0.)
            checked.append(dict(mesh=mesh,values=a.size,max_dex=abs(a-old).max()))
    return checked

def alternatives(v, b, halo, ids, w):
    """Match the six distinct log speeds with fixed or independent source parameters."""
    cols = COLUMNS[halo]
    q = v[ids,0]
    h = v[ids,cols].reshape(-1,len(R))
    yq,yh = (variants(np.log10(vec),np.log(R)) for vec in (q,h))
    qb,hb = b[ids,0],b[ids,cols].reshape(-1,len(TRIP))
    for logs,curve in ((yq,qb),(yh,hb)):
        test = curve@w.T/2
        np.testing.assert_allclose(np.linalg.norm(test,axis=1),
                                   np.linalg.norm(logs["shape"],axis=1),atol=1.e-13,rtol=1.e-10)
    qi = ids[:,None]
    hj = np.repeat(ids,9)[None,:]
    for name,allowed in (("matched",qi==hj),("mass_only",qi%16==hj%16),
                         ("maps_only",qi//16==hj//16),("free",np.ones_like(qi==hj))):
        i,j,k,diff,_ = closest(qb,hb,allowed)
        target = (qb[:,None,PEAK]-hb[None,:,PEAK])[allowed]
        result = dict(mode=name,pairs=int(allowed.sum()),low_dex=target.min(),high_dex=target.max(),
                      joint_dex=abs(diff[k]),largest_at=label(TRIP[k]),q_joint=ids[i],h_joint=ids[j//9],
                      halo_joint=j%9)
        for measure,x in yq.items():
            i,j,d = least(x,yh[measure],allowed)
            result[measure+"_pct"] = precision(d)["upper_speed_percent"]
            result[measure+"_q"] = ids[i]
            result[measure+"_h"] = ids[j//9]
            result[measure+"_offset"] = j%9
        yield result


def leakage(witnesses):
    if len(witnesses)!=288:
        raise ValueError("Missing tracer response")
    for beam,cut,ring in product(ALL,(1.78,1.85),R):
        rows = [r for r in witnesses if r["beam"]==beam and
                float(r["cut_kpc"])==cut and float(r["ring"])==ring]
        x = np.array([float(r["ratio"]) for r in rows])
        if len(x)!=4 or not np.isfinite(x).all():
            raise ValueError("Invalid tracer response")
        yield dict(beam=beam,cut_kpc=cut,ring=ring,lo=x.min(),hi=x.max())


def run(root,job,out):
    out.mkdir()
    fields,witnesses = data(root,job)
    write_csv(out/"baseline.csv",benchmark(fields,Path("provenance/results/ddo133_joint_1753212/products")))
    write_csv(out/"sources.csv",[dict(id=i,ml=m,origin=o,pa=p,light=l,gas=g)
                                 for i,(m,o,p,l,g) in enumerate(SOURCES)])
    write_csv(out/"inner.csv",list(leakage(witnesses)))
    tested,bounds,distances = [],[],[]
    use,_,w = transform(TRIP)
    np.testing.assert_array_equal(use,OUTER)
    values = {key:bend(v) for key,v in fields.items()}
    for (mesh,anchor),v in fields.items():
        b = values[mesh,anchor]
        for ib,beam in enumerate(ALL):
            common = dict(mesh=mesh,anchor=anchor,beam=beam)
            for name in ("mean","local"):
                t = TYPES.index(name)
                speed,curve = v[:,ib,t],b[:,ib,t]
                contrasts = [(alt,mesh,ib,TYPES.index(alt)) for alt in (name+"128",name+"64")]
                if name=="mean":
                    contrasts += [(s,mesh,ib,TYPES.index(s)) for s in ("step1","azimuth64")]
                if mesh=="base":
                    contrasts += [("resolution","fine",ib,t),("box","wide",ib,t)]
                if ib:
                    contrasts.append(("smoothing",mesh,0,t))
                for tag,m,h,f in contrasts:
                    test = changes(speed,curve,fields[m,anchor][:,h,f],values[m,anchor][:,h,f])
                    tested.append(dict(**common,stat=name,change=tag,**test))
                for halo,sel in COLUMNS.items():
                    d = b[:,:,t,:1]-b[:,:,t,sel]
                    for centre in ("both","iorio","p3"):
                        chosen = np.array([i for i,s in enumerate(SOURCES) if centre in ("both",s[1])])
                        for ml in ML:
                            ids = chosen[chosen//16==ML.index(ml)]
                            if not np.isfinite(d[ids,ib]).any():
                                if name=="mean":
                                    raise ValueError("Missing matched mean")
                                continue
                            summary = extrema(d[ids,ib],d[ids,0],d[ids%16,ib],ids)
                            bounds.append(dict(**common,stat=name,halo=halo,centre=centre,ml=ml,**summary))
                        if name=="mean" and centre!="p3":
                            for row in alternatives(speed,curve,halo,chosen,w):
                                distances.append(dict(**common,halo=halo,centre=centre,**row))
    if sum(r["stat"]=="mean" for r in bounds)!=648 or len(distances)!=576:
        raise ValueError("Missing primary summary")
    write_csv(out/"matched.csv",bounds)
    write_csv(out/"changes.csv",tested)
    write_csv(out/"choices.csv",distances)
    display(bounds,out)


def display(rows,out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    plt.rcParams.update({"font.family":"STIXGeneral","mathtext.fontset":"stix",
                         "font.size":11,"axes.labelsize":11,"pdf.fonttype":42})
    fig,axes = plt.subplots(1,2,figsize=(6.29,3.46),sharex=True,sharey=True)
    fig.subplots_adjust(left=.125,right=.986,bottom=.173,top=.988,wspace=0)
    chosen = [r for r in rows if r["anchor"]=="assigned" and r["stat"]=="mean"
              and r["centre"]=="both" and r["beam"] in ALL[:3]]
    low = min(0.,min(r["low_dex"] for r in chosen))*1000
    high = max(0.,max(r["high_dex"] for r in chosen))*1000
    for ax,halo in zip(axes,FAMILIES):
        ax.set_xlim(-.55,2.55)
        ax.set_ylim(low-.08*(high-low),high+.38*(high-low))
        ax.axhline(0.,lw=.9,color=".45",ls=(0,(3,2)))
        ax.text(.5,.942,halo.upper(),ha="center",va="center",transform=ax.transAxes,fontweight="bold")
        for ix,(beam,colour,marker,title) in enumerate(zip(ALL[:3],("#363f52","#007e88","#b74621"),
                                                           ("o","s","D"),("Intrinsic","Robust","Natural"))):
            for pos,ml in enumerate(sorted(ML)):
                group = [r for r in chosen if r["beam"]==beam and r["ml"]==ml and r["halo"]==halo]
                if len(group)!=3 or any(r["pairs"]!=144 for r in group):
                    raise ValueError("Incomplete range")
                lo,hi = min(r["low_dex"] for r in group),max(r["high_dex"] for r in group)
                ax.plot([pos+.21*(ix-1)]*2, [1.e3*lo,1.e3*hi],lw=1.65,
                        marker=marker,ms=4.3,color=colour,label=title if pos==0 else None)
        ax.set_xticks(range(3),[str(m) for m in sorted(ML)])
        ax.yaxis.set_major_locator(MaxNLocator(7,prune="both"))
        ax.tick_params(direction="in",right=True,top=True,labelsize=10)
        ax.legend(loc="upper center",bbox_to_anchor=(.5,.90),ncol=3,frameon=False,fontsize=11,
                  handlelength=.75,handletextpad=.24,columnspacing=.51,borderaxespad=.2)
    axes[0].set_ylabel(r"$10^3(B_{\mathrm{Q}}-B_{\mathrm{H}})$  (dex)")
    fig.text(.55,.047,r"$\Upsilon_{3.6}$  ($M_\odot/L_{\odot,3.6}$)",ha="center")
    fig.savefig(out/"ddo133_beam.pdf",metadata={"CreationDate":None,"ModDate":None})
    fig.savefig(out/"ddo133_beam.png",dpi=175)
    plt.close(fig)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
