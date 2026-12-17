"""Plot the exclusion threshold implied by the archived NGC 2403 force family."""
from itertools import product
from pathlib import Path
import csv
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

from rar_halo_cone import angle_bound

S=np.array([3.49,8.45]); Z=.5; R=np.sqrt(S*S-Z*Z)
FAMILIES={'fixed_height_0.2':'Fixed $h=0.2$ kpc','matched_heights':'Common $h$',
          'independent_heights':'Independent $h$'}
COLORS=('#286a9a','#cb7047','#424242')


def threshold(deflection,s,offset):
    target=deflection-np.arcsin(offset/s)
    if target<=0: return np.nan
    return brentq(lambda q: angle_bound(q)-target,.001,1.)


def main():
    profiles=json.loads(Path('profiles.json').read_text())
    groups={}
    for p in profiles:
        groups.setdefault((p['box'],p['cell_kpc']),[]).append(p)
    minima={family:[] for family in FAMILIES}
    for group in groups.values():
        assert len(group)==8
        for q,b in product(group,repeat=2):
            x,y=np.array(q['qumond'])-np.array(b['newtonian'])
            parallel=(R[:,None]*x+Z*y)/S[:,None]
            transverse=(R[:,None]*y-Z*x)/S[:,None]
            assert np.all(parallel>0)
            angles=np.arctan2(transverse,parallel).min(axis=1)
            minima['independent_heights'].append(angles)
            if q['h']==b['h']:
                minima['matched_heights'].append(angles)
                if q['h']==.20: minima['fixed_height_0.2'].append(angles)
    assert [len(v) for v in minima.values()]==[12,48,192]
    minimum={k:np.min(v,axis=0) for k,v in minima.items()}
    # Reproduce the signs of the independently archived margins in all three cases.
    registered=json.loads(Path('height_summary.json').read_text())['cases']
    for item in registered:
        i=np.flatnonzero(S==item['s_kpc']).item()
        gamma=angle_bound(item['q0'])+np.arcsin(item['offset_kpc']/S[i])
        assert (minimum[item['case']][i]>gamma)==(item['worst_gap']['min_gap']>0)
    offsets=np.linspace(0,1.0,201)
    rows=[]; detail=[]
    plt.rcParams.update({'font.size':10,'axes.labelsize':10,'legend.fontsize':10,
                         'font.family':'serif','pdf.fonttype':42,'axes.linewidth':.8})
    fig,axes=plt.subplots(1,2,figsize=(7.0,3.0),sharex=True,sharey=True)
    fig.subplots_adjust(left=.095,right=.965,bottom=.17,top=.95,wspace=0)
    for i,ax in enumerate(axes):
        for (family,label),color,style in zip(FAMILIES.items(),COLORS,('-','--',':')):
            angle=minimum[family][i]
            values=np.array([threshold(angle,S[i],d) for d in offsets])
            ax.plot(offsets,values,color=color,ls=style,lw=1.8,label=label)
            rows.extend(dict(radius_kpc=R[i],height_kpc=Z,case=family,offset_kpc=d,
                             q_threshold='' if np.isnan(t) else t) for d,t in zip(offsets,values,strict=True))
            found={}
            for d in (0.,.25,.5,1.):
                t=threshold(angle,S[i],d); found[str(d)]=None if np.isnan(t) else float(t)
            detail.append(dict(R=float(R[i]),z=Z,case=family,combinations=len(minima[family]),
                               minimum_deflection_deg=float(np.degrees(angle)),thresholds=found))
        ax.text(.04,.94,f'$R={R[i]:.2f}$ kpc',ha='left',va='top',transform=ax.transAxes)
        ax.set_xlim(0,1); ax.set_ylim(.35,1.0)
        ax.set_xticks([0,.25,.5,.75,1]); ax.tick_params(direction='in',top=True,right=True)
        ax.set_xlabel('$d$ (kpc)')
    axes[0].set_ylabel(r'Threshold $q_{\rm g}$')
    axes[0].set_xticklabels(['0','0.25','0.5','0.75','1'])
    axes[0].xaxis.get_major_ticks()[-1].label1.set_visible(False)
    axes[1].legend(loc='lower right',frameon=False,handlelength=2.0)
    fig.savefig('halo_cone_threshold.pdf')
    fig.savefig('halo_cone_threshold.png',dpi=180)
    plt.close(fig)
    with Path('thresholds.csv').open('x') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n'); writer.writeheader(); writer.writerows(rows)
    Path('summary.json').write_text(json.dumps(detail,indent=2,allow_nan=False)+'\n')
    print(json.dumps(detail,indent=2,allow_nan=False))


if __name__=='__main__': main()
