"""CDM force after changing CIC origins without evolving the particles again."""
import json
import numpy as np
from peak_particle_phase import read,centres,deposit,bits
from peak_force_kernel import kernel

ref=np.genfromtxt("reference.csv",delimiter=",",names=True,dtype=None,encoding="utf8")
def archived(level,r,method):
    x=ref[(ref['level']==level)&(ref['radius']==r)&(ref['method']==method)]
    np.testing.assert_array_equal(centres,np.stack([x[k] for k in 'ijk'],1))
    return np.stack([x[k] for k in ('gx','gy','gz')],1)

def measure(grid,h,offset):
    n=16//h
    j=np.indices((2*n+1,)*3).reshape(3,-1).T-n
    dx=(j+offset)*h
    d=np.linalg.norm(dx,axis=1)
    keep=d<16
    j,dx,d=j[keep],dx[keep],d[keep]
    assert abs(centres).max()+16+h<=68
    K=np.hstack([(kernel(d,r)-kernel(d,16))[:,None]*dx for r in (4,8)])/(4*np.pi)
    np.testing.assert_allclose(K.sum(axis=0),0,atol=1e-13)
    size=len(grid)
    stride=np.array([size*size,size,1])
    ijk=j@stride
    origin=(centres//h+size//2)@stride
    return np.stack([grid.ravel()[o+ijk]@K for o in origin]).reshape(len(centres),2,3)

fields={}
for level,h in ((13,2),(14,1)):
    x,m,scale=read('l'+str(level),level)
    records=[]
    for offset in bits*.5:
        grid=deposit(x,m,h,offset)
        records.append(scale*measure(grid,h,offset))
    del x,m,grid
    for i,r in enumerate((4,8)):
        a=fields[level,r]=np.array(records)[:,:,i]
        np.testing.assert_allclose(a[-1],archived(level,r,"cic"),rtol=1e-9,atol=1e-25)
        assert np.isfinite(a).all()

norm=np.linalg.norm
out={}
for r in (4,8):
    def change(method):
        return archived(13,r,method)-archived(14,r,method)
    y=change("amr")
    z=change("direct")
    x=fields[13,r]-fields[14,r]
    mean=x.mean(axis=0)
    row=out[r]={}
    for level in (13,14):
        direct=archived(level,r,"direct")
        a=fields[level,r]
        row[level]=dict(native_vs_direct=norm(a[-1]-direct)/norm(direct),
                        mean_vs_direct=norm(a.mean(axis=0)-direct)/norm(direct))
    # Normalize each difference by its own fine-resolution reference.
    row['native']=norm(x[-1])/norm(fields[14,r][-1])
    row['average']=norm(mean)/norm(fields[14,r].mean(axis=0))
    row['direct']=norm(z)/norm(archived(14,r,'direct'))
    row['amr']=norm(y)/norm(archived(14,r,'amr'))
    for key,v in [('native_minus_mean',x[-1]-mean),('mean_minus_direct',mean-z),
                  ('direct_change',z),('amr_minus_native',y-x[-1])]:
        row[key]=dict(projection=np.vdot(y,v)/norm(y)**2,relative_norm=norm(v)/norm(y))
    np.testing.assert_allclose(sum(a['projection'] for a in row.values()
                               if isinstance(a,dict) and 'projection' in a),1,atol=1e-13,rtol=0)
np.savez_compressed('forces.npz',centres=centres,offsets=bits*.5,
                    **{f'L{level}_R{r}':a for (level,r),a in fields.items()})
print(json.dumps(out,indent=2,allow_nan=False))
