"""Plot force forecasts and H I image errors. No rotation measurements."""
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt


def read(key):
    with open(key+'.csv') as f:
        return list(csv.DictReader(f))

def arr(rows,key):
    return np.array([float(r[key] or 'nan') for r in rows])

plt.rcParams.update({'font.size':10,'axes.spines.top':True,'axes.spines.right':True,
                     'xtick.direction':'in','ytick.direction':'in','pdf.fonttype':42})
summary=read('summary')
s=arr(summary,'strength')
assert len(s)==17 and np.all(np.diff(s)>0)
cross=read('cross')
pairs=read('pairs')
assert len(cross)==85 and len(pairs)==170
folds=('major-','major+','minor-','minor+')
by_side={(r['training'],float(r['strength'])):r for r in cross}
by_prior={(r['prior'],float(r['strength'])):r for r in pairs if r['training']=='full'}
priors={'constant':'constant_sfr_broad','formed':'broad_formed_mass'}
columns={'full':'min_speed_fraction','triple':'outer_three','five':'all_five'}
for v,row in zip(s,summary,strict=True):
    assert row['full_support5']==by_side['full',v]['full_mask_support5']
    for pk,prior in priors.items():
        for group,key in columns.items():
            assert row[group+'_'+pk]==by_prior[prior,v][key]
output=[]
for metric,column in [('rms_test','mean_heldout_rms'),('rms_test_pair','mean_heldout_rms_pair')]:
    vals=np.asarray([[float(by_side[f,v][metric]) for v in s] for f in folds])
    np.testing.assert_allclose(vals.mean(axis=0),arr(summary,column),rtol=1.e-12)
    for label,values in zip(('mean',*folds),[vals.mean(axis=0),*vals],strict=True):
        i=values.argmin()
        row=dict(metric=metric,training=label,strength=s[i],minimum=values[i],
                 score_at_1=values[s==1].item(),score_at_100=values[s==100].item())
        for k in ('full_support5',*[g+'_'+p for g in columns for p in priors]):
            row[k]=summary[i][k]
        output.append(row)
with open('best.csv','w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(output[0]),lineterminator='\n')
    writer.writeheader()
    writer.writerows(output)
a,b='#135c87','#bd5526'
fig,(left,right)=plt.subplots(1,2,figsize=(8.25,3.5))
fig.subplots_adjust(left=.085,right=.975,bottom=.19,top=.968,wspace=.32)
for ax in (left,right):
    ax.set_xscale("log")
    ax.set_xlim(.215,1425)
    ax.set_xticks([.3,1,3,10,30,100,300,1000],['0.3','1','3','10','30','100','300','1000'])
    ax.set_xlabel("H I smoothing strength")
    ax.tick_params(which='both',right=True,top=True)
    ax.grid(axis='y',alpha=.2)
for key,num,color,label in [('full_constant',0,a,'Constant SFR'), ('full_formed',1,b,'Formed mass')]:
    y=arr(summary,key)*100
    left.plot(s,y,'o-' if num==0 else 's--',color=color,lw=1.35,ms=4,label=label)
    left.scatter(s[arr(summary,'full_support5')==0],y[arr(summary,'full_support5')==0],
                 facecolor='white',edgecolor=color,marker='s' if num else 'o',zorder=5,s=18)
left.set_ylabel('Minimum speed difference (%)')
left.text(.96,.69,'Rings 4 and 5',ha='right',va='top',transform=left.transAxes)
left.set_ylim(-2,1.20*np.nanmax([arr(summary,k) for k in ("full_formed","full_constant")])*100)
left.legend(loc="upper right",frameon=False,handlelength=1.6,borderpad=.2)
for key,color,style,label in [('mean_heldout_rms',a,'o-','All radii'),('mean_heldout_rms_pair',b,'s--','3–5 beam widths')]:
    right.plot(s,arr(summary,key),style,color=color,lw=1.35,ms=4,label=label)
lo,hi=right.get_ylim()
right.set_ylim(lo,hi+.53*(hi-lo))
right.set_ylabel('H I prediction error (rms in σ)')
right.legend(loc='upper left',frameon=False,handlelength=1.6,borderpad=.2)
for ax in (left,right):
    ax.axvline(s[np.argmin(arr(summary,'mean_heldout_rms'))],ymax=.60 if ax is left else 1, color='#777777',ls=':',lw=1,zorder=0)
for ext in ('pdf','png'):
    fig.savefig('smoothing.'+ext,dpi=160)
