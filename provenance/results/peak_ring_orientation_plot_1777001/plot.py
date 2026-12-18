"""Compare directional grid errors to the isolated three-radius signal."""
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ref=abs(json.loads(Path('base.json').read_text())['isolated']['gap_dex'])
arr=np.load('full/contrasts.npz',allow_pickle=False)
base=np.load('base/contrasts.npz',allow_pickle=False)
for key in base:
    np.testing.assert_array_equal(arr[key],base[key])
with open('full/orientation.tsv') as f:
    table=list(csv.DictReader(f,delimiter='\t'))
plt.rcParams.update({'font.size':11,'axes.labelsize':11,'legend.fontsize':11,'pdf.fonttype':42})
fig,axes=plt.subplots(1,2,figsize=(9.2,3.9),sharex=True,sharey=True)
fig.subplots_adjust(left=.105,right=.985,top=.97,bottom=.24,wspace=0)
entries=[('pair','One diameter','#9c3e24'),('sector','Two 45° sectors','#006785'),('full','Full annulus','#26282d')]
for ax,j,lev,title in zip(axes,(1776944,1776892),(21,22),('71 pc','35 pc')):
    for v,name,color in entries:
        key=f'bank_{j}_{lev}_{v}_shift'
        y=100*arr[key]/ref
        row,=[r for r in table if int(r['job'])==j and int(r['level'])==lev and r['view']==v and r['mesh']=='shift']
        np.testing.assert_allclose(abs(y).max(),100*float(row['max_abs_over_ref']))
        if v=='full':
            ax.axhline(y[0],color=color,ls='--',lw=1.3,label=name)
        else:
            assert len(y)==1024
            ax.plot(np.arange(513)*180/1024,y[:513],color=color,lw=1.6,label=name)
    ax.set_xlim(0,90)
    ax.set_xticks([0,15,30,45,60,75,90])
    ax.grid(axis='y',lw=.5,color='.87')
    ax.set_axisbelow(True)
    ax.tick_params(direction='in',top=True,right=True)
    ax.text(.95,.94,title,ha='right',va='top',transform=ax.transAxes,weight='bold')
axes[0].get_xticklabels()[-1].set_visible(False)
axes[0].set_ylabel('Grid shift / model difference (%)')
axes[1].legend(loc='upper left',frameon=False)
lo,hi=axes[0].get_ylim()
axes[0].set_ylim(min(lo,-8),max(85,hi*1.5))
fig.text(.54,.118,'Angle to the refinement boundary normal (degrees)',ha='center')
fig.text(.54,.035,'Synthetic disc with a gas ring at 2.18 kpc',ha='center',color='#454b54')
for suffix in ('png','pdf'):
    fig.savefig('angular_shift.'+suffix,dpi=165)
