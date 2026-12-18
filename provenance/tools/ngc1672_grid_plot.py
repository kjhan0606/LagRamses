"""Nominal NGC 1672 CO maps. Separate radial mean and single-ray diagnostics."""
import json
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

settings=[(384,192),(512,256),(512,192),(768,288),(768,192)]
names=['phangs_geometry','hi_geometry','infrared_geometry']
labels=['PHANGS','H I','Infrared']
colors=['#24649a','#bf531d','#13806c']
marker=['o','s','^']
src=Path('source')
audit=json.loads((src/'summary.json').read_text())
report={}
for g in names:
    group=report[g]={}
    for n,L in settings:
        folder=src/g
        with open(folder/f'forces_{n}_{L}.csv') as f:
            rows=list(csv.DictReader(f))
        assert len(rows)==9 and all(v['case']=='measured' for v in rows)
        a,=[v for v in rows if float(v['stellar_offset'])==float(v['concentration_offset'])==0]
        v=audit[g][f'{n}_{L}_qumond']
        r=np.array([120,152,184])
        t=np.log(r[1]/r[0])/np.log(r[2]/r[0])
        ratio=np.array([float(a[f'q_{i}_ms2'])/float(a[f'h_{i}_ms2']) for i in r])
        gap=np.dot([t-1,1,-t],np.log10(ratio))
        np.testing.assert_allclose(gap,float(a['gap']),atol=1e-12)
        group[f'{n}_{L}']=dict(gap=gap,
            counts={k:x['nonpositive'] for k,x in v.items()},
            stellar_min=v['stellar']['min_radial_pms2'],centre_min=v['centre']['min_radial_pms2'],
            stellar_peak_tangent_ratio=max(v['stellar']['tangent_rms_over_mean']))
    d=np.array([[float(x['gap']) for x in csv.DictReader(open(src/g/f'forces_{n}_{L}.csv'))]
                for n,L in settings])
    group['changes_dex']={key:float(abs(d[j]-d[i]).max()) for key,i,j in [
        ('box_500pc',0,1),('box_375pc',2,3),('refine_500_375pc',0,2),('refine_375_250pc',2,4)]}

plt.rcParams.update({'font.size':10,'legend.fontsize':10})
fig,(ax,bx)=plt.subplots(2,1,figsize=(6.0,5.3),sharex=True,gridspec_kw={'hspace':0})
fig.subplots_adjust(left=.16,right=.98,bottom=.19,top=.98)
x=np.arange(len(settings))
for i,g in enumerate(names):
    group=report[g]
    data=[group[f'{n}_{L}'] for n,L in settings]
    style=dict(color=colors[i],marker=marker[i],markersize=5,ls='none')
    ax.plot(x+.16*(i-1),[1000*v['gap'] for v in data],label=labels[i],**style)
    for key,dx,fc in [('centre',-.036,colors[i]),('stellar',.036,'white')]:
        bx.plot(x+.24*(i-1)+dx,[v['counts'][key] for v in data],markerfacecolor=fc,**style)
for panel in (ax,bx):
    for edge in [1.5,3.5]:panel.axvline(edge,color='.7',lw=.8,ls=':')
    panel.grid(axis='y',alpha=.18)
    panel.set_xlim(-.5,4.5)
    panel.tick_params(direction='in',top=True,right=True)
ax.set_ylabel(r'$C_{\rm Q}-C_{\rm NFW}$ (mdex)')
ax.set_ylim(0,15)
ax.legend(loc='upper center',ncol=3,frameon=False)
bx.set_ylabel('Non-inward QUMOND rays')
bx.set_ylim(-3,69)
bx.set_yticks([0,15,30,45,60])
bx.legend(handles=[Line2D([],[],marker='o',ls='none',color='.25',mfc=fc,label=label)
                    for fc,label in [('.25','Centre cell average'),('white','Stellar mass average')]],
          ncol=2,frameon=False,loc='upper center')
bx.set_xticks(x,[f'{1000*L/n:.0f}\n{L}' for n,L in settings])
bx.set_xlabel('Cell width (pc)\nBox length (kpc)')
for ext in ['png','pdf']:fig.savefig('grid.'+ext,dpi=160)
print(json.dumps(report,indent=2,allow_nan=False))
