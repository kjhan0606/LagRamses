"""Plot and validate the prediction at fixed angular radii in J124433."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

target='WALLABY J124433-021916'
priors=('constant_sfr_broad','broad_formed_mass')
with open('rings.csv') as f:
    rings=[r for r in csv.DictReader(f) if r['name']==target and r['selection']=='aperture']
with open('joint.csv') as f:
    joint=[r for r in csv.DictReader(f) if r['name']==target]
for table in ('rings','joint','native'):
    with open('first_'+table+'.csv') as f:
        prev=list(csv.DictReader(f))
    with open(table+'.csv') as f:
        new=list(csv.DictReader(f))
    assert [r for r in new if r.get('halo',r.get('host')) in ('m11i','NFW')]==prev
haloes=sorted(set(r['halo'] for r in rings)-{'NFW'})
fig,axes=plt.subplots(1,2,figsize=(8.1,3.95),sharey=True)
fig.subplots_adjust(left=.101,right=.985,bottom=.17,top=.97,wspace=0)
plt.rcParams['pdf.fonttype']=42
points=[]
for ax,prior,title in zip(axes,priors,('Constant SFR','Formed mass'),strict=True):
    ax.set_xlim(0,3)
    ax.set_xticks([.5,1.5,2.5])
    ax.set_xlabel('Radius (beam widths)')
    ax.grid(axis='y',color='.91',lw=.6)
    ax.set_axisbelow(True)
    ax.axhline(0,c='.25',ls='--',lw=.8)
    ax.text(.04,.95,title,transform=ax.transAxes,fontsize=10,va='top')
    def lookup(tag):
        return [r for r in rings if r['prior']==prior and r['halo']==tag]
    def vector(items,k):
        return np.array([float(t[k]) for t in items])
    ref=lookup('m11i')
    assert len(ref)==3
    offsets=np.linspace(-.26,.26,len(haloes)+1)
    for i,label in enumerate(haloes+['NFW']):
        subset=lookup(label)
        if not subset:
            continue
        assert [t['ring'] for t in subset]==['1','2','3']
        key,=[r for r in joint if r['prior']==prior and r['halo']==label and r['selection']=='aperture']
        cond=[r for r in joint if r['prior']==prior and r['halo']==label and r['selection']=='mass_window']
        nmatch=int(cond[0]['ndraw']) if cond else ''
        near=label!='NFW' and abs(float(key['mass_offset_at_median']))<=.3
        assert not near or nmatch>0
        y=vector(subset,'diff50')
        lo,hi=vector(subset,'diff16'),vector(subset,'diff84')
        x=np.array([.5,1.5,2.5])+offsets[i]
        color='#075e7b' if near else ('#bd4e14' if label=='NFW' else '#777f86')
        marker={'m11b':'o','m11d':'s','m11e':'^','m11h':'v','m11i':'P','NFW':'D'}[label]
        ax.errorbar(x,y,yerr=[y-lo,hi-y],fmt=marker,c=color,ms=5.5,capsize=2,lw=1,
                    mfc=color if (near or label=='NFW') else 'white',label=label)
        points.append(dict(prior=prior,halo=label,n=key['ndraw'],n_mass_window=nmatch,
                           mass_offset=key['mass_offset_at_median'],diff1=y[0],diff2=y[1],diff3=y[2],
                           joint=key['raw1_50'],outer=key['raw2_50'],shape_outer=key['shape2_50']))
axes[0].set_ylabel(r'$V_{\rm Q}-V_{\rm model}$ (km s$^{-1}$)')
low,high=axes[0].get_ylim()
axes[0].set_ylim(low,high+.29*(high-low))
for ax in axes:
    handles,names=ax.get_legend_handles_labels()
    idx=[0,3,1,4,2,5]
    ax.legend([handles[k] for k in idx],[names[k] for k in idx],ncol=3,loc='upper left',bbox_to_anchor=(.015,.91),fontsize=10,frameon=False,
              borderaxespad=0,columnspacing=.9,handlelength=1,handletextpad=.4)
for suffix in ('pdf','png'):
    fig.savefig('j124433.'+suffix,dpi=170)
with open('j124433.csv','x') as f:
    w=csv.DictWriter(f,fieldnames=list(points[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(points)
