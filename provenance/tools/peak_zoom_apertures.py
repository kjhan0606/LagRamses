"""Dependence of initial compression on the comoving averaging volume."""
import csv,json,sys
from pathlib import Path
import numpy as np
from scipy.io import FortranFile
from g434_matched_density import grafic_density
from ramses_snapshot_units import M_PER_KPC, CRITICAL_DENSITY_H1

assert sys.argv[1:] in ([], ["--reference"])
calibrated = bool(sys.argv[1:])
if calibrated:
    pilot_fields = dict(np.load("pilot_values.npz", allow_pickle=False))
    scaling = json.loads(Path("music/comparison.json").read_text())
sites=dict(np.load('sites.npz',allow_pickle=False))
ref=dict(np.load('motion.npz',allow_pickle=False))
with open('pilot.tsv') as f:
    pilot=list(csv.DictReader(f,delimiter='\t'))
assert len(pilot)==6
widths=[0,2,4,6,8]

def stencil(r):
    h=(r or 4)+1
    off=np.indices((2*h+1,)*3).reshape(3,-1).T-h
    rr=(off**2).sum(axis=1)
    w=(rr<=r*r).astype(float) if r else np.exp(-rr*.5)*(abs(off).max(axis=1)<=4)
    n=int(np.count_nonzero(w))
    w/=w.sum()
    cube=w.reshape((2*h+1,)*3)
    grad=np.stack([((np.roll(cube,1,i)-np.roll(cube,-1,i))/2).ravel() for i in range(3)],axis=1)
    np.testing.assert_allclose(off.T@grad,np.eye(3),atol=1e-13)
    np.testing.assert_allclose(grad.sum(axis=0),0,atol=1e-13)
    keep=(w>0)|(grad!=0).any(axis=1)
    return off[keep],w[keep],grad[keep],n

def measure(coords,st,rho,vel):
    off,w,grad,n=st
    result=[]
    for j in range(0,len(coords),128):
        ix=tuple(((coords[j:j+128,None,:]+off)%256).transpose(2,0,1))
        den=rho[ix]
        p=den[:,:,None]*vel[ix]
        avg=den@w
        u=np.einsum('bni,n->bi',p,w)/avg[:,None]
        fixed=-np.einsum('bni,ni->b',p,grad)
        rate=fixed+np.sum(u*(den@grad),axis=1)
        result.append(np.column_stack((avg,rate)))
    return np.vstack(result)

out={}
stats={}
for m in 'ql':
    folder=Path('music')/m/'ics/level_008'
    d,h=grafic_density(folder/'ic_deltab')
    rho=1+d
    assert rho.min()>0
    with FortranFile(folder/'ic_deltab','r') as f:
        header=f.read_record(np.uint8)
    v=np.empty(d.shape+(3,))
    for i,c in enumerate('xyz'):
        with FortranFile(folder/('ic_velb'+c),'r') as f:
            np.testing.assert_array_equal(f.read_record(np.uint8),header)
            for z in range(256):
                v[:,:,z,i]=f.read_reals('<f4').reshape(256,256).T
    conv=365.25*86400*1e6/(h['aexp']*h['cell_mpc']*M_PER_KPC)
    mass=CRITICAL_DENSITY_H1*(h['h0']/100)**2*h['omega_b']*h['cell_mpc']**3
    stats[m]=dict(mean_baryon_mass_msun={str(l):mass/8**(l-8) for l in range(8,17)})
    for r in widths:
        st=stencil(r)
        for k,c in sites.items():
            data=measure(c,st,rho,v)
            data[:,1]*=conv
            assert np.isfinite(data).all() and np.all(data[:,1]!=0)
            if not r:
                baseline = pilot_fields[f"{k}_{m}_0"] if calibrated else data
                np.testing.assert_allclose(baseline[:,1],ref[k+'_'+m][:,1],rtol=1e-8,atol=1e-16)
                data[:,0]-=1
            else:
                data[:,0]*=mass*st[-1]
            out[f'{k}_{m}_{r}']=data

if calibrated:
    assert out.keys() == pilot_fields.keys()
    for key, cur in out.items():
        group, m, r = key.rsplit("_", 2)
        prev = pilot_fields[key]
        fv = scaling[m+"/ic_velbx"]["expected"]
        fd = scaling[m+"/ic_deltab"]["expected"]
        # A constant density contributes the analytic mean gas mass to each sphere.
        mean = stats[m]["mean_baryon_mass_msun"]["8"]*stencil(int(r))[-1] if int(r) else 0.
        np.testing.assert_allclose(cur[:,0]-mean, fd*(prev[:,0]-mean),
                                   atol=1e-8*max(1.,mean),rtol=1e-6)
        x,y = prev[:,1], cur[:,1]
        stats[key] = dict(changed=int(np.count_nonzero(x*y<0)), positive=int((y>0).sum()),
                          rms_ratio=np.linalg.norm(y)/np.linalg.norm(x),
                          beyond_velocity_scaling=np.linalg.norm(y-fv*x)/np.linalg.norm(y))

for k in sites:
    a,b=[np.stack([out[f'{k}_{m}_{r}'][:,1]>0 for r in widths]) for m in 'ql']
    stable=(a==a[0])&(b==b[0])
    stats[k+'_sites']=dict(total=len(sites[k]),both_signs_unchanged=stable.sum(axis=1).tolist(),
        opposite=(a!=b).sum(axis=1).tolist(),stable_all=int(stable.all(axis=0).sum()))
with open('apertures.tsv','x') as f:
    wr=csv.writer(f,delimiter='\t',lineterminator='\n')
    wr.writerow('sample_signs radius_cells radius_mpc_h gas_q_msun rate_q_per_myr gas_l_msun rate_l_per_myr signs'.split())
    for row in pilot:
        key=row['sample_signs']
        k,i=key[0],int(row['source_index'])
        assert sites[k][i].tolist()==[int(row['i'+x]) for x in 'xyz']
        for r in widths[1:]:
            q,l=[out[f'{k}_{m}_{r}'][i] for m in 'ql']
            wr.writerow([key,r,r*100/256,*q,*l,''.join('P' if a[1]>0 else 'M' for a in (q,l))])
np.savez_compressed('values.npz',**out)
print(json.dumps(stats,indent=2,allow_nan=False))
