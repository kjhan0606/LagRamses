"""Paired resolution sensitivity of acceleration increments at the early epoch."""
from pathlib import Path
import csv
import json
import numpy as np
import matplotlib.pyplot as plt

def load(key):
    return json.loads(Path(key+'.json').read_text())

pair=load('pair')['48']
data={**load('qn'),**load('l')}
meta=load('triple')['metadata']
dx=2*meta['q']['dx_kpc']
radii=[0,2,4,8,16]
steps=[1,2,4,8]
branches={'q':'QUMOND','n':'Newtonian gas','l':r'$\Lambda$CDM'}
rows=[]
for b in branches:
    np.testing.assert_allclose([2*meta[b]['dx_kpc'],meta[b]['aexp']],
                               [dx,.01007596192292711],rtol=1e-12)
    for kind in ['full','residual']:
        for s in steps:
            k=f'{s}_{kind}'
            for r in radii:
                v=data[b][str(r)][k]
                assert np.isfinite(list(v.values())).all()
                c,f=v['coarse_rms'],v['fine_rms']
                assert min(c,f)>0 and abs(v['cosine'])<=1+1e-14
                np.testing.assert_allclose(v['relative_l2']**2,
                    (1-c/f)**2+2*c/f*(1-v['cosine']),atol=1e-13,rtol=1e-10)
                np.testing.assert_allclose(v['fine_over_raw'],f/data[b]['0'][k]['fine_rms'])
                if r==0 and b in 'qn':
                    for name,value in pair[k][b].items():
                        np.testing.assert_allclose(v[name],value,rtol=1e-10,atol=0)
                rows.append(dict(branch=b,component=kind,sep_kpc=s*dx,
                                 radius_kpc=r*dx,**v))
with open('sensitivity.csv','x') as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)

plt.rcParams.update({'font.size':10,'xtick.direction':'in','ytick.direction':'in'})
fig,axes=plt.subplots(2,2,figsize=(9,6.5),sharex=True,sharey='row',
                      gridspec_kw=dict(wspace=0,hspace=0))
for col,kind in enumerate(['full','residual']):
    for row,field in enumerate(['relative_l2','fine_over_raw']):
        ax=axes[row,col]
        for b,color,mark in zip(branches,['#0072B2','#D55E00','#008368'],'os^'):
            y=np.array([[data[b][str(r)][f'{s}_{kind}'][field] for s in steps] for r in radii])
            assert y.min()>0
            ax.fill_between(range(5),y.min(1),y.max(1),color=color,alpha=.14)
            ax.plot(range(5),y[:,2],marker=mark,color=color,label=branches[b],
                    markerfacecolor='none',lw=1.4,ms=5)
        ax.tick_params(top=True,right=True)
        ax.set_xticks(range(5),['0']+[f'{r*dx:.2f}' for r in radii[1:]])
        if row==0:
            ax.set_yscale('log')
            ax.text(.05,.94,['Full increments','Mean gradient removed'][col],
                    transform=ax.transAxes,va='top')
        else:
            ax.set_xlabel('Smoothing radius (kpc)')
lo,hi=axes[0,0].get_ylim()
axes[0,0].set_ylim(lo,hi*(hi/lo)**.50)
axes[0,0].set_ylabel('Relative RMS difference')
axes[1,0].set_ylabel('Smoothed / raw RMS (L14)')
axes[0,0].legend(loc='upper right',bbox_to_anchor=(1,.99),frameon=False,fontsize=10)
fig.subplots_adjust(top=.92,bottom=.11,right=.98,left=.11)
for ext in ['png','pdf']:
    fig.savefig('sensitivity.'+ext,dpi=160)
