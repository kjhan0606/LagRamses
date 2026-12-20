"""Compare field amplitudes and phases at the same final expansion factor."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

stats=json.loads(Path("stats.json").read_text())
fig,axes=plt.subplots(1,2,figsize=(8.1,3.65),sharex=True,gridspec_kw={"wspace":.26})
for key,label,color,sym in (('l','ΛCDM','#1d5e86','s'), ('q','QUMOND','#b34621','o')):
    series=stats[key]['growth_response'][1:]
    edges=np.array([v['modes'] for v in series])
    np.testing.assert_array_equal(edges[:,0],[4,8,16,32,64,96])
    assert edges[-1,1]==112
    full,cut,r,delta=np.array([[t[k] for k in ('full_rms','second_rms','correlation','residual_rms')]
                               for t in series]).T
    np.testing.assert_allclose(delta**2,full**2+cut**2-2*r*full*cut,rtol=1e-9,atol=1e-17)
    assert np.all(abs(r)<=1)
    x=np.sqrt(edges.prod(1))
    for ax,y in zip(axes,(cut/full,r)):
        ax.errorbar(x,y,xerr=[x-edges[:,0],edges[:,1]-x],color=color,marker=sym,
                    capsize=2,ms=4,ls='none',label=label)
    print(label,cut/full,r)
for ax,base in zip(axes,(1.,0.)):
    ax.axhline(base,ls=':',lw=.85,color='.5',zorder=0)
    ax.set_xscale('log',base=2)
    ax.set_xlim(3.5,124)
    ax.set_xticks([4,8,16,32,64,112],['4','8','16','32','64','112'])
    ax.tick_params(direction='in',right=True,top=True)
axes[0].set(ylim=(0,6.4),ylabel='Growth rms ratio (filtered / full)')
axes[1].set(ylim=(-.16,1.15),ylabel='Correlation of the growth fields')
axes[0].legend(loc='upper left',frameon=False,fontsize=10)
axes[1].text(.06,.41,'Gas density contrast\n$z=99$ to $z=48.98$',transform=axes[1].transAxes,fontsize=10)
fig.supxlabel(r'Fourier mode $k L / (2\pi)$',fontsize=11,y=.015)
fig.subplots_adjust(left=.085,right=.987,bottom=.19,top=.97)
for suffix in ('pdf','png'):
    fig.savefig('growth.'+suffix,dpi=160)
