"""Locate the tagged HLLC cell without assuming an MPI to disk ordering."""
import json
from pathlib import Path
import numpy as np
from scipy.io import FortranFile

record=Path('initial.txt').read_text().split()
assert record[:4]==['RAR_QUMOND_FLUX_V1','0','1','0']
dt,rho,*p=map(float,record[4:9])
assert dt==.085 and len(p)==3
header=None
def read(name):
    global header
    with FortranFile('ic8/ic_'+name,'r') as f:
        h=f.read_record(np.uint8)
        assert h.size==48 and tuple(h[:12].view('<i4'))==(256,)*3
        if header is None:
            header=h
        np.testing.assert_array_equal(h,header)
        return np.stack([f.read_reals('<f4').reshape(256,256) for _ in range(256)]).T.astype(float)
d=read("deltab")
dx,x,y,z,a,om,ol,h0,ob=map(float,header[12:].view('<f4'))
assert abs(a-.01)<1e-8 and x==y==z==0 and abs(dx*256*h0/100-100)<1e-4
# Reader takes Omega_m from the float header and Omega_b from the namelist.
predicted=(1+d)*.0493017/om
idx=np.where(abs(predicted-rho)<1e-7)
v=np.stack([read('velb'+s)[idx] for s in 'xyz'],axis=1)
target=np.array(p)/rho
assert len(v)>0
scale=a/(256*dx*h0)
error=np.linalg.norm(v*scale-target,axis=1)/np.linalg.norm(target)
order=np.argsort(error)
print('candidates',len(v),'scale',scale,'rho',rho,'om',om,'momentum/rho',target)
for i in order[:5]:
    site=tuple(int(u[i]) for u in idx)
    print(site,predicted[site],d[site],v[i],error[i])
i=order[0]
site=tuple(int(u[i]) for u in idx)
assert (error<1e-5).sum()==1 and abs(predicted[site]-rho)<1e-11
Path('site.json').write_text(json.dumps(dict(xyz=site,initial_density=rho,ic_delta=d[site],
    predicted_density=predicted[site],velocity_kms=v[i].tolist(),relative_velocity_error=error[i],
    density_candidates=len(v),owner=13,local_cell=397413),indent=2)+'\n')
