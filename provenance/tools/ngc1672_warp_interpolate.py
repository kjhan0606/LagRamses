"""Locate a candidate warp amplitude to check with a fresh field solve."""
import csv
import json
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import least_squares
from ngc2403_external_halo import halo_structure,dm_v2,M_PER_KPC

angles=np.array([120,152,184]); R=angles*np.pi/(180*3600)*19.4*1000
factor=R*M_PER_KPC/1e6

def measured(path,baseline=False):
    with open(path,newline='') as f:
        rows=[x for x in csv.DictReader(f) if x['case']=='measured' and (not baseline or int(x['mesh'])==768)]
    assert len(rows)==9
    row,=[x for x in rows if float(x['stellar_offset'])==0 and float(x['concentration_offset'])==0]
    return row

def vec(row,key):
    return np.array([float(row[f'{key}_{i}_ms2']) for i in angles])
base=measured('baseline.csv',True)
warp=[base]+[measured(k+'.csv') for k in ('positive','plus075','plus100')]
amplitude=np.array([0,.35,.75,1.])
b=np.stack([vec(row,'b') for row in warp])
assert np.isfinite(b).all() and (b>0).all()
interp=PchipInterpolator(amplitude,b,axis=0,extrapolate=False)
for a,value in zip(amplitude,b):np.testing.assert_allclose(interp(a),value,rtol=1e-14)
reference=np.sqrt(vec(base,'q')*factor)*np.sin(np.deg2rad(42.6))
lo,hi=json.load(open('continuous.json'))['mass_range_msun']
lower=[np.log(lo),-.11,.35];upper=[np.log(hi),.11,.75]
def residual(v):
    mass=np.exp(v[0]);r200,c=halo_structure(mass,v[1])
    vhalo=np.sqrt(interp(v[2])*factor+dm_v2(R,mass,r200,c))
    return vhalo*np.sin(np.deg2rad(42.6+np.array([0,v[2],0])))-reference
fits=[least_squares(residual,[np.log(m),dc,a],bounds=(lower,upper),xtol=1e-13,gtol=1e-13,ftol=1e-13)
      for m in (5e12,1e13,1.6e13) for dc in (-.08,0.,.08) for a in (.4,.55,.7)]
best=min(fits,key=lambda fit:np.max(abs(residual(fit.x))))
assert best.success and np.isfinite(best.x).all()
print(json.dumps({'amplitude_deg':float(best.x[2]),'halo_mass_msun':float(np.exp(best.x[0])),
                  'concentration_offset_dex':float(best.x[1]),'estimated_residual_kms':residual(best.x).tolist(),
                  'max_abs_estimated_residual_kms':float(np.max(abs(residual(best.x)))),
                  'warning':'Interpolation proposes a field solve. It is not a verified physical solution.'},indent=2))
