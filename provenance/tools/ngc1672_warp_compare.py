"""Compare one fixed NFW witness against the nominal and warped QUMOND fields."""
import csv
import json
import numpy as np
from ngc2403_external_halo import halo_structure,dm_v2,M_PER_KPC

angles=np.array([120,152,184])
r=angles*np.pi/(180*3600)*19.4*1000
factor=r*M_PER_KPC/1e6

def measured(path, baseline=False):
    with open(path,newline='') as f:
        rows=[x for x in csv.DictReader(f) if x['case']=='measured' and (not baseline or int(x['mesh'])==768)]
    assert len(rows)==9
    row,=[x for x in rows if float(x['stellar_offset'])==0 and float(x['concentration_offset'])==0]
    return row

def vec(row,model):
    out=np.array([float(row[f'{model}_{a}_ms2']) for a in angles])
    assert (out>0).all()
    return out
with open('bounds.csv',newline='') as f:
    candidates=[x for x in csv.DictReader(f) if x['geometry']=='phangs_geometry' and x['grid']=='768_192' and x['case']=='measured']
assert len(candidates)==1
witness=candidates[0]
mass=float(witness['m200_msun']); concentration=float(witness['c200'])
r200,_=halo_structure(mass,0.)
halo=dm_v2(r,mass,r200,concentration)
baseline=measured('baseline.csv',True)
flatq=np.sqrt(vec(baseline,'q')*factor)
flath=np.sqrt(vec(baseline,'b')*factor+halo)
np.testing.assert_allclose(flatq,[float(witness[f'q_{a}_kms']) for a in angles],rtol=1e-11)
np.testing.assert_allclose(flath,[float(witness[f'halo_{a}_kms']) for a in angles],rtol=1e-11)
base_inc=np.deg2rad(42.6)
flat_los_q=flatq*np.sin(base_inc)
flat_los_h=flath*np.sin(base_inc)
output={'halo_m200_msun':mass,'halo_c200':concentration,'radii_arcsec':angles.tolist(),
        'interpretation':'Mean-force equivalent speeds projected on a model major axis; no observed velocities enter.',
        'q_flat_los_kms':flat_los_q.tolist(),'h_flat_los_kms':flat_los_h.tolist(),'cases':{}}
for name,amp in [('negative',-.35),('positive',.35)]:
    row=measured(name+'.csv')
    q=np.sqrt(vec(row,'q')*factor)
    h=np.sqrt(vec(row,'b')*factor+halo)
    inclination=base_inc+np.deg2rad([0,amp,0])
    q_los=q*np.sin(inclination); h_los=h*np.sin(inclination)
    for key,target,candidate in [('flat_q_warped_h',flat_los_q,h_los),('warped_q_flat_h',q_los,flat_los_h),
                                 ('both_warped',q_los,h_los)]:
        diff=candidate-target
        output['cases'][name+'_'+key]={'difference_h_minus_q_kms':diff.tolist(),
                                      'max_abs_difference_kms':float(abs(diff).max())}
    output['cases'][name]={'q_los_kms':q_los.tolist(), 'halo_los_kms':h_los.tolist()}
print(json.dumps(output,indent=2,allow_nan=False))
