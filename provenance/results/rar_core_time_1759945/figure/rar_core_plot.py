"""Compare fixed pilot profiles as a function of the coreNFW clock."""
import csv
import json
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

from rar_core_time import decode, dual, dyn
from rar_halo_core import DM, light, operators, distances, save, curve, ratios


def contrasts(r,err):
    idx=np.array(list(combinations(range(len(r)),4)))
    x=np.log10(r)
    mat=np.zeros((len(idx),len(r)))
    d=x[idx][:,:,None]-x[idx][:,None,:]+np.eye(4)
    mat[np.arange(len(idx))[:,None],idx]=1/d.prod(axis=-1)
    mat/=(np.abs(mat)@err)[:,None]
    np.testing.assert_allclose(mat@np.vander(x,3),0.,atol=1.e-10)
    return mat


def calculate(groups, reference, name, i, anchor, im, dc):
    g=groups[i]
    if g['galaxy']!=name:
        raise ValueError('Galaxy changed')
    if name=='DDO154':
        assert g['setting']==dict(height_kpc=.65,box_kpc=64,mesh=1024)
        assert g['tracer']=='circular'
    r,b,q,s,w=decode(g)
    wnorm=w/(abs(w)@s)[:,None]
    quad=contrasts(r,s)
    m=g['photometry'][anchor]['mass_msun'][im]
    core=1.75*light()[name]
    dark,rv,c=curve(r,m,dc)
    op=operators(r,w,s,False)
    def profile(t,frac=1.):
        n=np.tanh(.04*t*np.sqrt(frac)/dyn(c))
        u=ratios(r,b,q,dark,core,n)
        a=abs(quad@u)
        v=abs(wnorm@u)
        end=abs(u[-1]-u[0])/(s[0]+s[-1])
        return dict(galaxy=name,age_gyr=t,clock_fraction=frac,n=n,
                    endpoint=end,quadratic_max=a.max(),pair_max=v.max(),
                    pair_index=int(np.argmax(v)),quad_index=int(np.argmax(a)),
                    mass=m,c=c,rc=core,**distances(u,op))
    rows=[profile(t) for t in np.linspace(0,14,281)]
    for k,key in ((0,'nfw'),(-1,'age14')):
        ref,=[d for d in reference if int(d['index'])==i and d['anchor']==anchor
              and float(d['mass'])==m and float(d['dc'])==dc and d['case']==key]
        y=rows[k]
        np.testing.assert_allclose([y["endpoint"],y["quadratic_max"],y["pair_max"]],
                 [float(ref[x]) for x in ("endpoint","quad","bend")],rtol=1.e-10)
    for row in rows[::40]:
        u=ratios(r,b,q,dark,core,row["n"])
        np.testing.assert_allclose(row["quadratic_max"],dual(u,r,s),atol=1.e-8)
    tests=[profile(t,frac) for t in (0.,12.,13.8,14.) for frac in (1.,DM)]
    for key in ('quadratic_max','pair_max'):
        def diff(t):
            z=profile(t)
            return z["endpoint"]-z[key]
        if diff(0.)*diff(14.)<0.:
            t=brentq(diff,0.,14.,xtol=1.e-12)
            sol=profile(t)
            print(name,key,"example of equality",t,sol['n'],sol["endpoint"])
            tests.append(sol)
    j=rows[-1]['pair_index']
    print(name,"pair",j,"radii",r[np.flatnonzero(w[j])],"weights",w[j,np.flatnonzero(w[j])])
    print(name,"min/max on plotted ages",min(z['endpoint'] for z in rows),
          max(z['endpoint'] for z in rows))
    return rows,tests


def draw(curves):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, StrMethodFormatter
    plt.rcParams.update({'font.family':'serif','font.size':9.5,'axes.labelsize':9.5,
                         'legend.fontsize':9.5,'mathtext.fontset':'stix',
                         'xtick.labelsize':8.5,'ytick.labelsize':8.5,
                         'axes.linewidth':.68,'pdf.fonttype':42})
    fig,axes=plt.subplots(1,2,figsize=(6.93,2.55))
    fig.subplots_adjust(left=.096,right=.988,bottom=.196,top=.976,wspace=0.)
    for i,(ax,rows) in enumerate(zip(axes,curves)):
        ages=[z['age_gyr'] for z in rows]
        for k,label,col,ls in [('endpoint','Endpoints','#00668B','-'),
                              ('quadratic_max','Best contrast removing a quadratic','#B54912','--'),
                              ('pair_max','Best single bend pair','#634182',':')]:
            v=[z[k] for z in rows]
            ax.plot(ages,v,ls,color=col,lw=1.55,label=label)
            ax.plot(ages[-1],v[-1],'o',color=col,ms=3.2,mew=.35,mec='white')
        ax.set_xlim(-.38,14.40)
        ax.set_yscale('log')
        ax.set_ylim(.009,10)
        ax.set_xticks(range(0,15,2))
        ax.yaxis.set_major_locator(FixedLocator([.01,.03,.1,.3,1.,3.]))
        ax.yaxis.set_major_formatter(StrMethodFormatter('{x:g}'))
        ax.tick_params(which='both',direction='in',left=True,right=True,top=True,bottom=True,
                       labelleft=(i==0))
        ax.axhline(1,color='.76',lw=.55,zorder=0)
        ax.set_xlabel(r'Star formation duration $t_{\rm SF}$ (Gyr)',labelpad=2.)
        ax.text(.045,.95,("NGC 7793","DDO 154")[i],transform=ax.transAxes,va="top")
    axes[0].set_ylabel(r'Separation $B$',labelpad=1.)
    axes[1].legend(loc='lower left',frameon=False,borderaxespad=.43,
                   handlelength=1.55,labelspacing=.22,handletextpad=.55)
    fig.savefig('core_separation.pdf',metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


if __name__=='__main__':
    groups=json.loads(Path('rings.json').read_text())
    with open('durations.csv') as f:
        reference=list(csv.DictReader(f))
    a,x=calculate(groups,reference,"NGC7793",0,"phangs_chabrier_stellar_mass",2,.11)
    b,y=calculate(groups,reference,"DDO154",15,"sparc_m_l_0p5",1,0.)
    save('sensitivity.csv',x+y)
    save('plotted.csv',a+b)
    draw((a,b))
