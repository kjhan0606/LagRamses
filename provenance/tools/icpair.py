"""Check if any affine score on both bends separates the simulated families."""
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull
from scipy.spatial.distance import cdist
from lvhis_na import read,save

def distance(q,h):
    # Distance from zero to convex hull of all pairwise differences.
    d = (q[:,None]-h[None,:]).reshape(-1,2)
    feasible = linprog(np.zeros(len(d)),A_eq=np.vstack([d.T,np.ones(len(d))]),
                      b_eq=[0.,0.,1.],method='highs')
    assert feasible.status in (0,2)
    if feasible.success:
        np.testing.assert_allclose(feasible.x@d,0,atol=1e-8)
        return 0.
    hull = d[ConvexHull(d).vertices]
    edge = np.roll(hull,-1,axis=0)-hull
    t = np.clip(-np.sum(hull*edge,axis=1)/np.sum(edge**2,axis=1),0,1)
    p = hull+t[:,None]*edge
    near = p[np.argmin(np.linalg.norm(p,axis=1))]
    dist = np.linalg.norm(near)
    u = near/dist
    np.testing.assert_allclose((q@u).min()-(h@u).max(),dist,atol=1e-9)
    return dist

def main(root):
    triangle = np.array([[0.,0.],[1,0],[0,1]])
    assert distance(triangle,triangle+.1)==0
    np.testing.assert_allclose(distance(triangle+[2.,0],triangle),1.)
    data = read(root/'gaps.csv')
    assert len(data)==288
    points = []
    for run in sorted({r['run'] for r in data}):
        for t in range(10,61,10):
            left,right = sorted([r for r in data if r['run']==run and int(r['myr'])==t
                                 and r['beam']=='LVHIS'],key=lambda x:int(x['mid']))
            assert (left['mid'],right['mid'])==('168','184')
            meta = {k:left[k] for k in ('run','origin','ml','spacing','pattern','reservoir','myr')}
            for model in ('q','halo'):
                points.append(dict(**meta,model=model,x=float(left[model]),y=float(right[model])))
    save('points.csv',points)
    rows = []
    for t in [10,20,30,40,50,60,0]:
        for centre in ('both','LVHIS','S4G'):
            keep = [p for p in points if (not t or int(p['myr'])==t)
                    and (centre=='both' or p['origin']==centre)]
            q,h = [np.array([[p['x'],p['y']] for p in keep if p['model']==law]) for law in ('q','halo')]
            diff = cdist(q,h)
            rows.append(dict(myr=t,origin=centre,count=len(q),paired_min=np.diag(diff).min(),
                             nearest=diff.min(),hull_distance=distance(q,h)))
    save('joint.csv',rows)

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':10,'pdf.fonttype':42})
    fig,axs = plt.subplots(1,2,figsize=(8,4),sharex=True,sharey=True,gridspec_kw={'wspace':0})
    for ax,t in zip(axs,[60,0]):
        for law,color,label in [('q','#00698c','QUMOND'),('halo','#b04412','Baryons + NFW')]:
            loc = [v for v in points if v['model']==law and (t==0 or int(v['myr'])==t)]
            z = np.array([(v['x'],v['y']) for v in loc])
            poly = z[ConvexHull(z).vertices]
            ax.fill(*poly.T,color=color,alpha=.10)
            ax.plot(*np.vstack([poly,poly[0]]).T,color=color,lw=.8,label=label)
            for origin,marker in [('S4G','^'),('LVHIS','o')]:
                use = [v['origin']==origin for v in loc]
                ax.scatter(*z[use].T,s=18,color=color,marker=marker,alpha=.75)
        ax.axhline(0,color='grey',lw=.5,zorder=-2)
        ax.axvline(0,color='grey',lw=.5,zorder=-2)
        ax.text(.04,.96,'60 Myr' if t else '10–60 Myr',ha='left',va='top',transform=ax.transAxes)
        ax.tick_params(direction='in',top=True,right=True,labelleft=ax is axs[0])
    axs[0].legend(loc='upper left',bbox_to_anchor=(0,.9),frameon=False)
    from matplotlib.lines import Line2D
    axs[1].legend(handles=[Line2D([],[],marker=m,color='0.25',ls='',label=s) for s,m in
                 [('LVHIS centre','o'),('S4G centre','^')]],loc='upper left',bbox_to_anchor=(0,.9),frameon=False)
    axs[0].set_ylabel(r'$B_{184}$ (km s$^{-1}$)')
    fig.supxlabel(r'$B_{168}$ (km s$^{-1}$)',fontsize=10,y=.04)
    fig.subplots_adjust(bottom=.18,top=.98,left=.11,right=.98)
    fig.savefig('bends.pdf')
    fig.savefig('bends.png',dpi=140)

if __name__=='__main__':
    main(Path(sys.argv[1]))
