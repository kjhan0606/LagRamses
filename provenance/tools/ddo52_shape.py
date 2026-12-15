"""Complete shape and one bend in DDO 52 using only the three published rings."""
import csv
from itertools import product
import json
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def coordinates(v):
    # Both axes are linear in log speed. Use the original frozen radii.
    a,b,c=np.log10(v)
    t=np.log(2.)/np.log(3.)
    return np.array([2*(b-(1-t)*a-t*c), c-a])


def check():
    report=json.loads(Path('report.json').read_text())
    d=report["ddo52"]
    data,err,refit=[np.array(d[k]) for k in ("published","error","refit")]
    q,h=[d[k]["nominal"] for k in ("qumond","nfw_plus_baryons")]
    def speeds(row):
        return np.array([float(row["v"+k]) for k in ("36","72","108")])
    means=[speeds(q),speeds(h),data,refit]
    points=np.array([coordinates(v) for v in means])
    np.testing.assert_allclose(points[:,0],[q['bend'],h['bend'],d['published_bend'],d['refit_bend']],
                               rtol=0.,atol=1.e-13)
    vertices=np.array([coordinates(data+np.array(sgn)*err) for sgn in product((-1,1),repeat=3)])
    hull=ConvexHull(vertices)
    if len(hull.vertices)!=6:
        raise AssertionError("Expected a hexagon")
    np.testing.assert_allclose(10**np.array([vertices[:,1].min(),vertices[:,1].max()]),
                               [d["ratio_lower"],d["ratio_upper"]],rtol=1.e-13)
    with open("ddo52.csv") as handle:
        rows=list(csv.DictReader(handle))
    # Test the intersection calculation independently in two log coordinates.
    positions=[]
    for row in rows:
        y=coordinates(speeds(row))
        slack=(hull.equations[:,:2]@y+hull.equations[:,2]).max()
        if abs(slack)<1.e-10 or (slack<0)!=(float(row["inflation"])<1.):
            raise ValueError("Point classification disagrees with common speed interval")
        positions.append(dict(model=row['model'],weighting=row["map"],mesh=int(row["mesh"]),
                        region=row["region"],ds=float(row["ds"]),dc=float(row["dc"]),
                        xy=y.tolist(),inside=bool(slack<0)))
    if len(positions)!=68:
        raise ValueError("Missing points")
    out=dict(vertices=vertices[hull.vertices].tolist(), nominal=points.tolist(),
             positions=positions)
    with open("polygon.json","x") as f:
        json.dump(out,f,indent=2,allow_nan=False)
    # Cross-check the conservative table against every pilot calibration range.
    for tracer,target in zip(("sparc","cb1989","circular"),(.477,6.489,1.868)):
        for grid in ("fine","coarse"):
            row=report[grid][tracer]
            if not (row["quad_sample"]<=row["quad_upper"]<row["outermost_bound"]<=row["outermost_sample"]):
                raise ValueError("Check the model envelopes")
        if abs(report['fine'][tracer]['outermost_bound']-target)>.001:
            raise ValueError("Unexpected endpoint result")
    return means,err,points,vertices[hull.vertices]


def draw():
    means,err,points,poly=check()
    plt.rcParams.update({"font.size":9.5,"font.family":"serif","mathtext.fontset":"stix",
                         "pdf.fonttype":42,"axes.linewidth":.75,"axes.labelpad":3,
                         "xtick.direction":"in","ytick.direction":"in","legend.frameon":False})
    fig,(a,b)=plt.subplots(1,2,figsize=(7.0,2.93))
    fig.subplots_adjust(left=.077,right=.986,bottom=.174,top=.976,wspace=.29)
    colors=('#006984','#b95115','#151e2a','#151e2a')
    labels=('QUMOND','Baryons + NFW','Published','Fixed angles')
    r=[36,72,108]
    a.set_xlim(25,119)
    a.set_ylim(24,72)
    a.set_xticks(r)
    a.set_yticks([30,40,50,60,70])
    a.set_xlabel(r'Angular radius (arcsec)')
    a.set_ylabel(r'Circular speed ($\mathrm{km\,s}^{-1}$)')
    b.set_xlim(-.215,.15)
    b.set_ylim(.087,.345)
    b.set_yticks([.1,.15,.2,.25,.3])
    b.set_xticks([-.2,-.1,0,.1])
    b.set_ylabel(r'$\log_{10}(V_{108}/V_{36})$')
    b.set_xlabel(r'Bend $C$ at $72^{\prime\prime}$ (dex)')
    b.fill(*poly.T,edgecolor='#869ba4',lw=.85,fc='#e5ebee',zorder=1)
    mid=points[:2,0].mean()
    b.axvline(mid,ls=(0,(3,3)),color='#52606c',lw=.9,zorder=2)
    b.text(mid+.009,.334,"Equal bend\nresiduals",ha='left',va='top',linespacing=1.04)
    for i,(v,xy,col,mark,label) in enumerate(zip(means,points,colors,("D","s","o","o"),labels)):
        opts=dict(color=col,marker=mark,mfc="white" if i==3 else col,ms=4.5 if i!=3 else 5.,
                  mew=1.05,zorder=4+i)
        if i!=2:
            a.plot(r,v,label=label,ls=('-','--','none','none')[i],lw=1.18,**opts)
        else:
            a.errorbar(r,v,yerr=err,label=label,ls='none',elinewidth=.9,capsize=2.6,**opts)
        b.plot(*xy,ls='none',**opts)
    handles,names=a.get_legend_handles_labels()
    seq=[names.index(k) for k in labels]
    a.legend([handles[j] for j in seq],labels,loc='upper left',handletextpad=.45,
             handlelength=1.60,labelspacing=.25,borderaxespad=.68,ncol=1)
    for ax in (a,b):
        ax.tick_params(top=True,right=True)
    fig.savefig('ddo52_shape.pdf',metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)


if __name__=="__main__":
    draw()
