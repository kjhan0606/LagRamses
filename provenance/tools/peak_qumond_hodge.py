"""Check the periodic face-centred QUMOND flux and its solenoidal residual."""
import json
from pathlib import Path
import numpy as np
from scipy.fft import rfftn,irfftn
from g434_matched_density import snapshot_density
from peak_uniform_force import forces


def solve(rhs,a0):
    n=len(rhs)
    assert rhs.shape==(n,n,n) and a0>0
    k=-4*n*n*np.sin(np.pi*np.arange(n)/n)**2
    lap=k[:,None,None]+k[None,:,None]+k[None,None,:n//2+1]
    lap[0,0,0]=1
    def poisson(s):
        mode=rfftn(s)/lap;mode[0,0,0]=0
        p=irfftn(mode)
        check=sum(np.roll(p,1,i)+np.roll(p,-1,i)-2*p for i in range(3))*n*n
        residual=np.linalg.norm(check-s)/np.linalg.norm(s)
        assert residual<1e-9
        return p,residual
    def divergence(v):return sum((v[i]-np.roll(v[i],1,i))*n for i in range(3))
    def face(p):return np.array([-(np.roll(p,-1,i)-p)*n for i in range(3)])
    def centre(v):return np.array([.5*(v[i]+np.roll(v[i],1,i)) for i in range(3)])
    pn,en=poisson(rhs)
    nf=face(pn);nc=centre(nf)
    flux=[]
    for i in range(3):
        magnitude=np.sqrt(nf[i]**2+sum((.5*(nc[j]+np.roll(nc[j],-1,i)))**2 for j in range(3) if j!=i))
        y=np.divide(a0,magnitude,out=np.zeros_like(magnitude),where=magnitude>0)
        flux.append(nf[i]*(1+2*y/(1+np.sqrt(1+4*y))))
    flux=np.array(flux)
    source=-divergence(flux)
    assert abs(source.mean())<1e-12*np.mean(abs(source))
    pq,eq=poisson(source)
    qf=face(pq);qc=centre(qf)
    residual=qf-flux
    diverr=np.linalg.norm(divergence(residual))/np.linalg.norm(source)
    assert diverr<1e-9
    b_ref,q_ref,_,_=forces(rhs,a0)
    np.testing.assert_allclose(nc,b_ref,rtol=1e-7,atol=1e-12*np.max(abs(b_ref)))
    np.testing.assert_allclose(qc,q_ref,rtol=1e-7,atol=1e-12*np.max(abs(q_ref)))
    return nc,qc,centre(flux),dict(newton_residual=en,qumond_residual=eq,flux_divergence_residual=diverr,
        face_residual_over_q=float(np.linalg.norm(residual)/np.linalg.norm(qf)),
        face_residual_mean=[float(x) for x in residual.mean(axis=(1,2,3))])

# The periodic single-mode case must have no nontrivial transverse part.
n=32
x=np.arange(n)[:,None,None]
rhs=np.broadcast_to(np.sin(2*np.pi*x/n),(n,n,n)).copy()
b,q,f,one=solve(rhs,.1)
assert one['face_residual_over_q']<1e-10
# A non-separable analytic source tests divergence freedom without spherical symmetry.
x,y,z=np.indices((n,n,n))
rhs=np.sin(2*np.pi*x/n)+.6*np.sin(2*np.pi*(x+y+z)/n)
b,q,f,oblique=solve(rhs,.1)
assert oblique['face_residual_over_q']>1e-5

target=json.loads(Path('target.json').read_text())
centre=(np.array(target['original_xyz'])+np.array(target['shift_xyz']))%256
info=dict(tuple(x.strip() for x in line.split('=')) for line in Path('info.txt').read_text().splitlines() if line.count('=')==1)
unit=float(info['unit_l'])/float(info['unit_t'])**2/100
delta,meta=snapshot_density(Path('data.h5'))
np.testing.assert_allclose(meta['aexp'],.01007596192292711,rtol=1e-10)
np.testing.assert_allclose([meta['omega_m'],meta['omega_b'],meta['h0']],[.0493017,.0493017,67.36],rtol=2e-6)
rhs=1.5*meta['omega_m']*meta['aexp']*meta['gas_mass_code']*(delta-delta.mean())
b,q,f,checks=solve(rhs,1.2e-10/unit)
off=np.indices((5,)*3).reshape(3,-1)-2
d2=(off**2).sum(0)
output={'scale_factor':meta['aexp'],'grid':256,'checks':checks,'one_dimensional_control':one,
        'nonseparable_control':oblique,'apertures':{}}
for r2 in (1,4):
    selected=off[:,d2<=r2]
    ix=tuple((centre[:,None]+selected)%256)
    gn,gq,face_alg=(x[(slice(None),)+ix]*unit for x in (b,q,f))
    m=np.linalg.norm(gn,axis=0)
    assert (m>0).all()
    local=gn*.5*(1+np.sqrt(1+4*1.2e-10/m))
    def mean_sub(v):return v-v.mean(axis=1,keepdims=True)
    qc,fc,lc=map(mean_sub,(gq,face_alg,local))
    output['apertures'][str(r2)]={'cells':len(m),
       'face_flux_difference_centered_over_q':float(np.linalg.norm(qc-fc)/np.linalg.norm(qc)),
       'cell_algebraic_difference_centered_over_q':float(np.linalg.norm(qc-lc)/np.linalg.norm(qc)),
       'face_vs_cell_algebraic_centered_over_q':float(np.linalg.norm(fc-lc)/np.linalg.norm(qc))}
print(json.dumps(output,indent=2,allow_nan=False))
