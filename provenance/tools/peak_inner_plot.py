"""Plot object-level sensitivity to selection and the force reference."""
import json
import numpy as np
from pathlib import Path
import matplotlib.pyplot as plt

plt.rcParams.update({'font.size':11,'pdf.fonttype':42,'mathtext.fontset':'dejavusans'})
fig,(top,low)=plt.subplots(2,1,figsize=(6.3,5.2),sharex=True)
fig.subplots_adjust(left=.16,right=.97,top=.975,bottom=.15,hspace=0)
for ax in (top,low):
    ax.tick_params(direction='in',top=True,right=True)
    ax.set_axisbelow(True)
    ax.axvspan(-.47,.47,color='#e4f2f1',zorder=-1)
    ax.grid(axis='y',color='#d8dce0',lw=.6)
    ax.set_xlim(-.47,4.47)
    ax.axvline(3.5,color='0.58',ls=':',lw=1)
for name,color,offset in [('Parent','#af4922',-.105),('Zoom','#005a76',.105)]:
    rows=list(json.loads(Path(name+'.json').read_text()).values())
    assert [r['cells'] for r in rows]==[7,19,27,33,257]
    if name=='Zoom':
        assert rows[0]['coarse_cic_fraction']==0 and rows[-1]['coarse_cic_fraction']>.5
    for ax,key,factor in [(top,'ratio',1),(low,'residual',100)]:
        for mode,marker,shift in [('mean_removed','o',-.04),('opposite_pairs','^',.04)]:
            y=np.array([r[mode][key] for r in rows])*factor
            x=np.arange(len(rows))+offset+shift
            ax.scatter(x,y,s=38,marker=marker,facecolors=color if marker=='o' else 'white',
                       edgecolors=color,linewidths=1.25,zorder=3)
top.set(ylim=(.65,.795),yticks=[.66,.69,.72,.75,.78],ylabel=r'$g_{\rm Q,rms}/g_{\Lambda{\rm CDM},\rm rms}$')
low.set(ylim=(10.6,15.55),yticks=[11,12,13,14,15],ylabel='Residual (%)',
        xticks=np.arange(5),xticklabels=['7','19','27','33','257'],xlabel='Number of base cells')
for ax,labels,colors,markers,fill in [
        (top,['Parent','Zoom'],['#af4922','#005a76'],['s','s'],[True,True]),
        (low,['Mean subtracted','Opposite pairs'],['0.2','0.2'],['o','^'],[True,False])]:
    for label,c,m,f in zip(labels,colors,markers,fill):
        ax.plot([],[],marker=m,color=c,markerfacecolor=c if f else 'white',ls='',label=label)
    ax.legend(loc='upper center',ncol=2,frameon=False,handletextpad=.1,borderpad=.2)
for ext in ('pdf','png'):
    fig.savefig('inner.'+ext,dpi=150)
