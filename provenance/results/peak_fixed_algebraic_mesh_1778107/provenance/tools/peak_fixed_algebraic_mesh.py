"""Compare QUMOND and local algebraic vectors for one fixed gas source."""
import json
from pathlib import Path
import numpy as np
from g434_matched_density import snapshot_density
from peak_mesh_response import transfer,test
from peak_uniform_force import forces

n0=256
target=json.loads(Path('target.json').read_text())
assert target['site']=='l_PP'
centre=(np.array(target['original_xyz'])+np.array(target['shift_xyz']))%n0
np.testing.assert_allclose((centre+.5)/n0,target['shifted_box'],rtol=0,atol=1e-14)
info=dict(tuple(x.strip() for x in line.split('=')) for line in Path('info.txt').read_text().splitlines() if line.count('=')==1)
unit=float(info['unit_l'])/float(info['unit_t'])**2/100
delta,meta=snapshot_density(Path('data.h5'))
np.testing.assert_allclose(meta['aexp'],.01007596192292711,rtol=1e-10,atol=0)
# Cosmological metadata can be serialized as single precision.
np.testing.assert_allclose([meta['omega_m'],meta['omega_b'],meta['h0']],
                           [.0493017,.0493017,67.36],rtol=2e-6,atol=0)
np.testing.assert_allclose(meta['aexp'],float(info['aexp']),rtol=1e-11)
assert np.isfinite(delta).all() and delta.min()>-1
test()
off=np.indices((5,)*3).reshape(3,-1)-2
d2=(off**2).sum(0)
ix=tuple((centre[:,None]+off)%n0)
factor=1.5*meta['omega_m']*meta['aexp']*meta['gas_mass_code']
result={'source':'QUMOND zoom gas restricted to L8, same source for both force laws',
        'aexp':meta['aexp'],'source_grid':256,'a0_ms2':1.2e-10,'grids':{}}
for n in (256,384,512):
    rhs=transfer(delta,n,128)
    rhs-=rhs.mean(); rhs*=factor
    gn,gq,en,eq=forces(rhs,1.2e-10/unit)
    # Restrict all fields to the same common Fourier modes and sample positions.
    b,q=[np.array([transfer(component,n0,128)[ix]*unit for component in field]) for field in (gn,gq)]
    del gn,gq,rhs
    item={'poisson_residuals':[en,eq],'apertures':{}}
    for k in (1,4):
        bn,qq=b[:,d2<=k],q[:,d2<=k]
        mag=np.linalg.norm(bn,axis=0)
        assert (mag>0).all()
        algebraic=bn*(.5*(1+np.sqrt(1+4*1.2e-10/mag)))
        residual=np.linalg.norm(qq-algebraic)/np.linalg.norm(qq)
        qc=qq-qq.mean(axis=1,keepdims=True)
        ac=algebraic-algebraic.mean(axis=1,keepdims=True)
        bc=bn-bn.mean(axis=1,keepdims=True)
        beta=np.sum(qc*bc)/np.sum(bc*bc)
        item['apertures'][str(k)]={'cells':int(qq.shape[1]),
          'absolute_algebraic_relative_l2':float(residual),
          'mean_subtracted_algebraic_relative_l2':float(np.linalg.norm(qc-ac)/np.linalg.norm(qc)),
          'mean_subtracted_best_scale':float(beta),
          'mean_subtracted_best_scale_relative_l2':float(np.linalg.norm(qc-beta*bc)/np.linalg.norm(qc))}
    result['grids'][str(n)]=item
print(json.dumps(result,indent=2,allow_nan=False))
