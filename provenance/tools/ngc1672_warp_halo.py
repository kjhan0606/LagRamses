"""Bound the best three-radius projected-speed match over continuous NFW halos."""
import csv
import json
import numpy as np
from ngc2403_external_halo import M_PER_KPC
from ngc1672_halo_bounds import refine

angles=np.array([120,152,184])
R=angles*np.pi/(180*3600)*19.4*1000
factor=R*M_PER_KPC/1e6

def measured(path, baseline=False):
    with open(path,newline='') as f:
        rows=[x for x in csv.DictReader(f) if x['case']=='measured' and (not baseline or int(x['mesh'])==768)]
    assert len(rows)==9
    x,=[x for x in rows if float(x['stellar_offset'])==0 and float(x['concentration_offset'])==0]
    return x

def field(row,model):
    x=np.asarray([float(row[f'{model}_{a}_ms2']) for a in angles])
    assert (x>0).all()
    return x
base=measured('baseline.csv',True)
q=np.sqrt(field(base,'q')*factor)*np.sin(np.deg2rad(42.6))
old=json.load(open('continuous.json'))
lo,hi=old['mass_range_msun']
assert 1e9<lo<hi<1e14

out={'halo_mass_range_msun':[lo,hi], 'concentration_offset_dex':[-.11,.11],
     'reference_q_los_kms':q.tolist(), 'cases':{}}
for name,amp,row in (('flat',0,base),('positive',.35,measured('positive.csv')),
                     ('negative',-.35,measured('negative.csv')),
                     ('plus075',.75,measured('plus075.csv')),('plus100',1.,measured('plus100.csv')),
                     ('candidate',.6175,measured('candidate.csv'))):
    b=field(row,'b')
    projection=np.sin(np.deg2rad(42.6+np.array([0,amp,0])))
    lower,upper,(velocity,mass,con)=refine(b,projection,R,q,lo,hi)
    np.testing.assert_allclose(np.max(abs(velocity-q)),upper,rtol=0,atol=1e-10)
    out['cases'][name]={'best_maximum_mismatch_bounds_kms':[lower,upper],
        'witness_m200_msun':mass,'witness_c200':con,'witness_los_kms':velocity.tolist(),
        'witness_h_minus_q_kms':(velocity-q).tolist()}
with open('continuous_bounds.csv',newline='') as f:
    refs=[r for r in csv.DictReader(f) if r['geometry']=='phangs_geometry' and r['grid']=='768_192' and r['case']=='measured']
assert len(refs)==1
ref=[float(refs[0]['speed_lower_kms']),float(refs[0]['speed_upper_kms'])]
# Flat-geometry bounds in the earlier file are in the disc plane.
flat=out['cases']['flat']['best_maximum_mismatch_bounds_kms']
assert flat[0] <= ref[1]*np.sin(np.deg2rad(42.6))+1e-3
assert flat[1] >= ref[0]*np.sin(np.deg2rad(42.6))-1e-3
print(json.dumps(out,indent=2,allow_nan=False))
