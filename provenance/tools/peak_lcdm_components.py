"""Reconstruct local LCDM gas and CDM forces at fixed proper radii."""
import json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from peak_particle_phase import read,centres,deposit,bits
from peak_gas_window import gas,window,radii
from peak_force_kernel import kernel

meta=json.loads(Path("fixed/summary.json").read_text())
epoch=meta["epoch"]
assert .01<epoch<.02 and meta["outer_pc"]==1458
stored=np.load("fixed/vectors.npz",allow_pickle=False)
np.testing.assert_array_equal(centres,stored["centres"])
norm=np.linalg.norm
fields={}
checks={}
for level,h in ((13,2),(14,1)):
    rho,unit,dx=gas('l',level,epoch)
    np.testing.assert_allclose(dx,meta['dx14_pc'][f'l{level}'],rtol=1e-10)
    bary,err=window(rho,unit,dx,level)
    checks[level]=dict(mean_gas_density=rho.mean(),moment_error=err,dx_pc=h*dx)
    outer=1458/dx
    x,m,scale=read('l'+str(level),level,epoch=epoch)
    near=cKDTree(x).query_ball_point(centres,outer)
    assert max(abs(centres.ravel()))+outer+h<=68
    def weights(z):
        d=norm(z,axis=1)
        return np.hstack([(kernel(d,r/dx)-kernel(d,outer))[:,None]*z for r in radii])*(scale/(4*np.pi))
    direct=np.array([m[ii]@weights(x[ii]-c) for c,ii in zip(centres,near,strict=True)])
    n=int(np.ceil(outer/h))
    j=np.indices((2*n+1,)*3).reshape(3,-1).T-n
    vectors=[]
    for offset in bits*.5:
        grid=deposit(x,m,h,offset)
        z=(j+offset)*h
        keep=norm(z,axis=1)<outer
        K=weights(z[keep])
        np.testing.assert_allclose(K.sum(0)/scale,0,atol=1e-13)
        stride=np.array([len(grid)**2,len(grid),1])
        index=j[keep]@stride
        origin=(centres//h+len(grid)//2)@stride
        vectors.append(np.stack([grid.ravel()[o+index]@K for o in origin]))
    del x,m,grid,near
    for key,val in [('gas',bary),('direct',direct),('native',vectors[-1]),('average',np.mean(vectors,axis=0))]:
        fields[f'{key}{level}']=val.reshape(len(centres),len(radii),3)
    fields[f'amr{level}']=np.stack([stored[f'l{level}_{r}'] for r in radii],axis=1)
out={}
for i,r in enumerate(radii):
    row=out[r]={}
    for key in ('gas','direct','native','average','amr'):
        a,b=[fields[f'{key}{l}'][:,i] for l in (13,14)]
        row[key]=dict(relative=norm(a-b)/norm(b),rms14=norm(b)/np.sqrt(len(b)))
        if key=='amr':
            np.testing.assert_allclose(row[key]['relative'],meta['inner_pc'][str(r)]['l']['relative'],rtol=1e-11)
        if key in ('direct','native','average'):
            u,v=[fields[f'{key}{l}'][:,i]+fields[f'gas{l}'][:,i] for l in (13,14)]
            target=fields['amr14'][:,i]
            row[key].update(total_relative=norm(u-v)/norm(v),total_vs_amr14=norm(v-target)/norm(target))
    row['gas_over_direct']=row['gas']['rms14']/row['direct']['rms14']
np.savez_compressed('components.npz',centres=centres,radii=radii,**fields)
print(json.dumps(dict(epoch=epoch,checks=checks,results=out),allow_nan=False,indent=2))
