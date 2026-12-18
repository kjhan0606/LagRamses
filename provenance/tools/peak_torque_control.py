"""Compare specific gas torques from paired baryon-only simulations."""
from pathlib import Path
import json
import numpy as np
from peak_torque_kernel import torque, validate
from peak_uniform_force import forces
from g434_matched_density import snapshot_density
from ramses_snapshot_units import physical_units, M_PER_KPC

validate()
report={}
sites=dict(np.load('sites.npz',allow_pickle=False))
coords=np.vstack(list(sites.values()))
assert len(coords)==54+13610+8192
fields={1:{},2:{}}
for model in ('q','n'):
    root=Path(model)
    path=root/'output_00001/data_00001.h5'
    d,meta=snapshot_density(path)
    a=meta['aexp']
    old=json.loads((root/'summary.json').read_text())
    assert old['steps']==621 and old['leaves']==256**3 and not (old['stars'] or old['sinks'])
    np.testing.assert_allclose(a,.020007157295234,rtol=1e-10,atol=0)
    np.testing.assert_allclose([meta['omega_m'],meta['omega_b']],[.0493017]*2,rtol=1e-6)
    u=physical_units(path,a,meta['boxlen_ini'],meta['h0'],meta['omega_m'])
    length=u.box_kpc*M_PER_KPC
    accel=length/u.time_seconds**2
    # Match peak_epoch_sites and peak_parent_tidal operation order.
    # Rounded text units agree physically but can change the last digits
    # in the difference of two nearly cancelling first moments.
    rhs=(d-d.mean())*1.5*meta['omega_m']*a*meta['gas_mass_code']
    h0=meta['h0']
    code_time=a**2*3.08e24/(h0*1e5)
    code_length=a*(meta['boxlen_ini']/(h0/100))*3.08e24
    a0=1.2e-8*code_time**2/code_length
    np.testing.assert_allclose(a0,1.2e-10/accel,rtol=1e-12,atol=0)
    gn,gq,en,eq=forces(rhs,a0)
    rms=np.linalg.norm(gq if model=='q' else gn)/np.sqrt(d.size)
    report[model]=dict(residual=[en,eq],rms=rms,logged=old['final_rms_force'],kpc=u.box_kpc/256)
    np.testing.assert_allclose(rms,old['final_rms_force'],rtol=1e-6,atol=0)
    assert d.min()>-1
    for s,bank in fields.items():
        for key,g in [('q',gq),('n',gn)]:
            bank[key+model]=torque(1+d,g,s,coords)*accel*length/256/1e6
    del gn,gq,g,rhs,d

def norm(x):
    return np.linalg.norm(x,axis=1)

for s,bank in fields.items():
    old=np.load(f'prior/torque_{s}.npz',allow_pickle=False)
    np.testing.assert_array_equal(coords,old['coords'][:len(coords)])
    for key,ref in [('qq','q'),('nq','qb')]:
        previous=old[ref][:len(coords)]
        diff=np.linalg.norm(bank[key]-previous)/np.linalg.norm(previous)
        report[f'replay_{key}_{s}']=diff
        assert diff<1.e-10
        np.testing.assert_allclose(bank[key],previous,rtol=1e-7,atol=1e-11)
    np.savez(f'control_{s}.npz',coords=coords,**bank)
    i=0
    for label,xyz in sites.items():
        sl=slice(i,i+len(xyz))
        i+=len(xyz)
        q,n,qn,nq=[bank[key][sl] for key in ('qq','nn','qn','nq')]
        gap=q-n
        gravity=.5*((qn-n)+(q-nq))
        gas=.5*((nq-n)+(q-qn))
        np.testing.assert_allclose(gravity+gas,gap,atol=1e-13)
        proj=lambda x: np.vdot(x,gap)/np.vdot(gap,gap)
        row=dict(gravity=proj(gravity),gas=proj(gas),gravity_at_n=proj(qn-n),gravity_at_q=proj(q-nq),
                 interaction=np.linalg.norm((qn-n)-(q-nq))/np.linalg.norm(gap))
        for tag,x,y in [('evolved',q,n),('fixed_n',qn,n),('fixed_q',q,nq)]:
            assert min(norm(x).min(),norm(y).min())>0
            angle=np.rad2deg(np.arctan2(norm(np.cross(x,y)),(x*y).sum(1)))
            row[tag]=dict(angle_deg=np.percentile(angle,[16,50,84]).tolist(),
                          ratio=np.percentile(norm(x)/norm(y),[16,50,84]).tolist(),
                          weighted_cosine=np.vdot(x,y)/np.linalg.norm(x)/np.linalg.norm(y))
        report[f'{label}_{s}']=row
print(json.dumps(report,indent=2,allow_nan=False))
