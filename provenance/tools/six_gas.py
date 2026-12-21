"""Compare total gas columns at the six initial pilot positions at a common epoch."""
import csv
import json
from pathlib import Path

import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib import patheffects
import numpy as np
from lcdm_g205_spatial_refinement_z49 import cell_keys, grid_parent_coordinates

with open('pilot.tsv') as stream:
    sites=list(csv.DictReader(stream,delimiter='\t'))
assert len(sites)==6
centres=np.array([[int(s['i'+k]) for k in 'xyz'] for s in sites])
assert len(np.unique(centres,axis=0))==6
with open('apertures.csv') as stream:
    refs={(r['site'],r['model'],int(r['radius_cells'])):float(r['final_delta']) for r in csv.DictReader(stream)}
side=41
off=np.indices((side,)*3).reshape(3,-1).T-side//2
r2=(off*off).sum(axis=1)
cell=100./256
maps={}
for branch in ('l','q'):
    parent=Path(branch)
    saved=json.loads((parent/'summary.json').read_text())['saved']
    with h5py.File(parent/'output_00001/data_00001.h5') as f:
        aexp=float(np.asarray(f['header'].attrs['aexp']).item())
        np.testing.assert_allclose(aexp,.10003091600664463,rtol=1e-10)
        grid=f['amr/level_8']
        assert not grid['son_flag'][:].any()
        pos=np.column_stack([grid[f'xg_{i}'][:] for i in (1,2,3)])
        keys=cell_keys(grid_parent_coordinates(pos,8),128)
        assert np.all(np.bincount(keys,minlength=128**3)==1)
        lookup=np.argsort(keys)
        gas=f['hydro/level_8/uold_1'][:].astype(float)
        assert gas.shape==(256**3,) and np.isfinite(gas).all() and gas.min()>0
        mean=gas.mean()
        np.testing.assert_allclose(mean,saved['gas_mass_code'],rtol=1e-10)
        for j,(site,center) in enumerate(zip(sites,centres),1):
            coords=(center+off)%256
            ix=8*lookup[cell_keys(coords//2,128)]+(coords%2)@np.array([1,2,4])
            density=gas[ix]/mean
            for r in (2,4,6,8):
                np.testing.assert_allclose(density[r2<=r*r].mean()-1,
                    refs[site['sample_signs'],branch,r],rtol=1e-9,atol=1e-12)
            maps[f'{branch}{j}']=density.reshape((side,)*3).mean(axis=2).T
np.savez_compressed('columns.npz',centres=centres,**maps)
# The logarithmic colour scale uses all pixels from both runs without clipping.
lo=min(im.min() for im in maps.values())
hi=max(im.max() for im in maps.values())
norm=LogNorm(lo,hi)
fig=plt.figure(figsize=(7.2,4.05))
grid=fig.add_gridspec(3,6,left=.09,right=.99,bottom=.17,top=.97,wspace=.025,hspace=.04)
half=side*cell/2
outline=[patheffects.withStroke(linewidth=1.8,foreground='black')]
for i,(branch,model) in enumerate([('l',r'$\Lambda$CDM'),('q','QUMOND'),('b','BIMOND')]):
    for j in range(1,7):
        ax=fig.add_subplot(grid[i,j-1])
        ax.set_aspect('equal')
        ax.set(xlim=(-half,half),ylim=(-half,half),xticks=[],yticks=[])
        if j==1:
            ax.set_ylabel(model,rotation=90,fontsize=10)
        for spine in ax.spines.values():
            spine.set_linewidth(.4)
            spine.set_color('.5')
        if branch=='b':
            ax.set_facecolor('#eeeeee')
            ax.text(.5,.5,'Not simulated',transform=ax.transAxes,ha='center',va='center',fontsize=7)
            continue
        image=ax.imshow(maps[f'{branch}{j}'],origin='lower',extent=(-half,half,-half,half),
                        interpolation='nearest',cmap='viridis',norm=norm)
        if i==0:
            ax.text(.05,.95,f'Region {j}',transform=ax.transAxes,ha='left',va='top',
                    fontsize=8,color='white',path_effects=outline)
        if (i,j)==(1,1):
            left,y=-half+.85,-half+1.0
            ax.plot([left,left+4],[y,y],color='white',lw=2,solid_capstyle='butt',path_effects=outline)
            ax.text(left+2,y+.42,'4 cMpc/h',ha='center',va='bottom',fontsize=7.2,
                    color='white',path_effects=outline)
cax=fig.add_axes([.26,.095,.52,.027])
bar=fig.colorbar(image,cax=cax,orientation='horizontal')
ticks=[x for x in (.1,.2,.3,.5,.7,1.,1.5,2.,3.,5.,10.,20.,30.,50.,100.) if lo<=x<=hi]
if len(ticks)>8:
    ticks=ticks[::2]
bar.set_ticks(ticks,labels=[f'{x:g}' for x in ticks])
bar.ax.minorticks_off()
bar.ax.tick_params(labelsize=8,length=2,pad=2)
bar.set_label(r'Gas column density / cosmic mean column density',fontsize=9,labelpad=1)
fig.savefig('six_gas.pdf',bbox_inches='tight',pad_inches=.04)
fig.savefig('six_gas.png',dpi=185,bbox_inches='tight',pad_inches=.04)
Path('map.json').write_text(json.dumps(dict(cell_cMpc_h=cell,side_cells=side,scale_bar_cMpc_h=4.,
    redshift=1/aexp-1,colour_range=[lo,hi],pilot_order=[s['sample_signs'] for s in sites],
    centres=centres.tolist(),models=['lcdm','qumond'],not_simulated=['bimond']),indent=2)+'\n')
