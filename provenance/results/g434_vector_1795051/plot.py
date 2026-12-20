"""Plot vector agreement after subtracting each region's mean acceleration."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

a = np.genfromtxt('windows.csv', delimiter=',', names=True)
summary = np.genfromtxt('summary.csv', delimiter=',', names=True)
assert len(a)==4096 and len(summary)==8
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'xtick.direction':'in','ytick.direction':'in'})
fig, axes = plt.subplots(1,2,figsize=(8,3.9), sharey=True)
fig.subplots_adjust(left=.112,right=.992,bottom=.19,top=.98,wspace=0)
styles = [('Lq','#096397','o','Fixed gas'),('Q','#b54a23','^','Evolved gas')]
for ax,cut,title in zip(axes,[0,4],['All modes',r'$kL_{\rm box}/(2\pi) \geq 4$'],strict=True):
    pick = a[(a['n']==256)&(a['center']==1)&(a['cut']==cut)]
    keep = pick[pick['overlap']==0]
    target = pick[pick['window']==0]
    assert len(keep)==509 and len(target)==1
    ref = summary[(summary['n']==256)&(summary['center']==1)&(summary['cut']==cut)]
    for tag,color,marker,_ in styles:
        key = 'cos_'+tag+'_L'
        for sample,main in [(keep,False),(target,True)]:
            x = sample['rms_'+tag]/sample['rms_L']
            y = sample[key]
            if main:
                np.testing.assert_allclose(y,ref[key])
            assert np.all(np.isfinite(x+y)) and np.all(x>0) and np.all(abs(y)<1.00001)
            ax.scatter(x,y,s=72 if main else 7,marker=marker,color=color,
                       alpha=1 if main else .2,edgecolor='black' if main else 'none',
                       linewidth=.9,zorder=4 if main else 2)
    ax.set_xscale('log')
    ax.axhline(0,c='.6',lw=.65,zorder=0)
    ax.axvline(1,ymax=.84,c='.6',lw=.65,ls='--',zorder=0)
    ax.tick_params(which='both',right=True,top=True)
    ax.text(.04,.955,title,ha='left',va='top',transform=ax.transAxes)
    ax.set_ylim(-1.12,1.51)
    ax.set_yticks([-1,-.5,0,.5,1])
axes[0].set_ylabel('Cosine with ΛCDM acceleration')
both = a[(a['n']==256)&(a['center']==1)&((a['overlap']==0)|(a['window']==0))]
ratios = np.concatenate([both['rms_'+k]/both['rms_L'] for k in ['Lq','Q']])
for ax in axes:
    ax.set_xlim(min(ratios)*.8,max(ratios)*1.25)
fig.supxlabel('rms acceleration relative to ΛCDM',y=.045,fontsize=10)
handles = [Line2D([],[],lw=0,marker=m,color=c,label=l) for _,c,m,l in styles]
axes[0].legend(handles=handles,loc='upper right',frameon=False,handletextpad=.15,borderpad=.1)
for ext in ('pdf','png'):
    fig.savefig('alignment.'+ext,dpi=160)
