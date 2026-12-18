"""Construct a projected-speed match using the archived single-halo witnesses."""
import csv
import json
import numpy as np

radii = (120, 152, 184)
i0 = np.deg2rad(42.6)
rows = list(csv.DictReader(open('bounds.csv', newline='')))
rows = [row for row in rows if row['geometry']=='phangs_geometry']
assert len(rows)==25
out={'inclination_reference_deg':42.6,
     'definition':'Keep both fixed-source force predictions unchanged and vary the halo projection inclination independently at each ring.',
     'groups':{}}
for row in rows:
    q=np.array([float(row[f'q_{r}_kms']) for r in radii])
    halo=np.array([float(row[f'halo_{r}_kms']) for r in radii])
    target=q*np.sin(i0)
    x=target/halo
    assert np.all((x>0)&(x<1))
    incl=np.arcsin(x)
    np.testing.assert_allclose(halo*np.sin(incl),target,rtol=2e-15,atol=1e-12)
    delta=np.rad2deg(incl-i0)
    case={'case':row['case'],'halo_m200_msun':float(row['m200_msun']),
          'halo_concentration':float(row['c200']),'reference_los_kms':target.tolist(),
          'inclination_shift_deg':delta.tolist(),'max_abs_shift_deg':float(max(abs(delta)))}
    out['groups'].setdefault(row['grid'],[]).append(case)
print(json.dumps(out,indent=2,allow_nan=False))
