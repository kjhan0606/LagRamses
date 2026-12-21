"""Project the verified tagged gas fields along the parent simulation z axis."""
import json
import runpy
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
import numpy as np

state = runpy.run_path('region_analysis.py')
assert Path('regions.csv').read_bytes()==Path('expected.csv').read_bytes()
fields = {b:f[0].reshape((49,)*3).sum(axis=2).T for b,f in state['fields'].items()}
cell = 100/256
coord = np.arange(-24,25)*cell
extent = (coord[0]-cell/2,coord[-1]+cell/2)*2
limits = {}
for b,im in fields.items():
    np.testing.assert_allclose(im.sum(),1.,atol=2e-12)
    ordered = np.sort(im.ravel())[::-1]
    level = ordered[np.searchsorted(np.cumsum(ordered),.9)]
    limits[b] = dict(contour=level, selected=im[im>=level].sum(),
                     max_cell=im.max(), inside_view=im[4:-4,4:-4].sum())
fig,axes = plt.subplots(1,2,figsize=(7.0,3.55),sharex=True,sharey=True)
fig.subplots_adjust(left=.10,right=.87,top=.97,bottom=.16,wspace=0)
cmap=plt.get_cmap('magma').copy()
cmap.set_bad(cmap(0))
styles = {'q':('white','-'),'l':('#72dfed','--')}
for ax,b,name in zip(axes,('l','q'),(r'$\Lambda$CDM','QUMOND')):
    im = ax.imshow(np.ma.masked_less_equal(fields[b],0),origin='lower',extent=extent,
                   cmap=cmap,norm=LogNorm(1e-6,.2,clip=True),interpolation='nearest')
    for key,(color,style) in styles.items():
        ax.contour(coord,coord,fields[key],levels=[limits[key]['contour']],
                   colors=[color],linewidths=.9,linestyles=[style])
    ax.set(xlim=(-20.5*cell,20.5*cell),ylim=(-20.5*cell,20.5*cell),
           xticks=[],yticks=[])
    ax.text(.04,.95,name,transform=ax.transAxes,ha='left',va='top',color='white',fontsize=11)
# Positions use the comoving image coordinates in Mpc/h.
length = 4.
x_end, y_bar = 7., -6.9
axes[1].plot([x_end-length,x_end],[y_bar,y_bar],color='white',lw=2,
             solid_capstyle='butt')
axes[1].text(x_end-length/2,y_bar+.38,'4 cMpc/h',color='white',
             ha='center',va='bottom',fontsize=10)
handles = [Line2D([0],[0],color=color,ls=style,lw=1.2,label=name)
           for (color,style),name in zip(styles.values(),('QUMOND 90%',r'$\Lambda$CDM 90%'))]
axes[0].legend(handles=handles,loc='lower left',fontsize=9,framealpha=.85,
               facecolor='#231c24',labelcolor='white',edgecolor='none')
bar = fig.colorbar(im,cax=fig.add_axes([.885,.205,.023,.69]))
bar.set_label('Tagged mass fraction per projected cell',fontsize=9)
fig.savefig('tagged_gas.pdf',bbox_inches='tight')
fig.savefig('tagged_gas.png',dpi=180,bbox_inches='tight')
Path('projection.json').write_text(json.dumps(limits,indent=2)+'\n')
