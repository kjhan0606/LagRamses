"""Contrast and speed limits for the same three registered radii."""
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
s=json.loads(Path('source/summary.json').read_text())
assert len(s['groups'])==15
grids=['384_192','512_256','512_192','768_288','768_192']
names=['phangs_geometry','hi_geometry','infrared_geometry']
labels=['PHANGS','H I','Infrared']
colors=['#205a92','#be4d1c','#007964']
plt.rcParams.update({'font.size':10,'legend.fontsize':10})
fig,(ax,bx)=plt.subplots(2,1,figsize=(6.3,5.8),sharex=True,gridspec_kw={'hspace':0})
fig.subplots_adjust(left=.17,right=.985,bottom=.19,top=.98)
x=np.arange(5)
def row(a,k):
    return np.array([d[k] for d in a])
for i,name in enumerate(names):
    a=[s['groups'][name+'_'+g] for g in grids]
    for k in ['paired','independent_gas']:
        diff=row(a,k+'_witness')-row(a,k+'_lower')
        np.testing.assert_allclose(diff,s['contrast_interpolation_bound_dex'],rtol=1e-7)
    y=row(a,'min_speed_bounds_kms')
    assert np.all((y[:,1]-y[:,0]>=0)&(y[:,1]-y[:,0]<.001))
    pos=x+.24*(i-1)
    style=dict(color=colors[i],marker=['o','s','^'][i],ms=5,ls='none')
    l,u=[1000*row(a,k) for k in ('independent_gas_lower','paired_lower')]
    assert (l<=u+1e-9).all()
    ax.vlines(pos,l,u,color=colors[i],lw=1)
    ax.plot(pos,u,**style)
    ax.plot(pos,l,mfc='white',**style)
    bx.plot(pos,y.mean(axis=1),label=labels[i],**style)
ax.axhline(0,lw=.7,color='.28',ls='--',zorder=0)
for panel in (ax,bx):
    panel.set_xlim(-.55,4.55)
    for edge in [1.5,3.5]:panel.axvline(edge,color='.67',lw=.8,ls=':')
    panel.grid(axis='y',alpha=.16)
    panel.tick_params(direction='in',top=True,right=True)
    bot,top=panel.get_ylim()
    panel.set_ylim(bot-.04*(top-bot),top+.27*(top-bot))
ax.legend(handles=[Line2D([],[],marker='o',ls='none',color='.22',mfc=c,label=k)
                   for c,k in [('.22','Same gas map'),('white','Independent gas choices')]],
          loc='upper center',ncol=2,frameon=False)
ax.set_ylabel('Minimum contrast gap\n($10^{-3}$ dex)')
bx.legend(loc='upper center',ncol=3,frameon=False)
bx.set_ylabel('Best maximum speed\ndifference (km s$^{-1}$)')
bx.set_xticks(x,['500\n192','500\n256','375\n192','375\n288','250\n192'])
bx.set_xlabel('Cell width (pc)\nBox length (kpc)')
for ext in ['png','pdf']:fig.savefig('halo.'+ext,dpi=155)
