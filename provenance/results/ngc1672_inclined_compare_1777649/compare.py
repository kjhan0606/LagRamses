"""Compare recomputed NGC 1672 fields under small global inclination shifts."""
import csv
import json
import numpy as np

radii=(120,152,184)
def read(path, baseline=False):
    with open(path,newline='') as f:
        rows=[r for r in csv.DictReader(f) if r['case']=='measured' and (not baseline or int(r['mesh'])==768)]
    data={(float(r['stellar_offset']),float(r['concentration_offset'])):r for r in rows}
    assert len(data)==9
    return data
m=read('minus/forces.csv')
z=read('baseline/forces_768_192.csv',True)
p=read('plus/forces.csv')
assert m.keys()==z.keys()==p.keys()
report={'definition':'Fields and source maps recomputed at global disc inclinations 42.25, 42.6 and 42.95 deg.',
        'radii_arcsec':radii,'halo_cases':{}}
for key in sorted(z):
    entries=[]
    for deg,table in ((-0.35,m),(0,z),(0.35,p)):
        row=table[key]
        assert row['geometry']=='phangs_geometry'
        inclination=np.deg2rad(42.6+deg)
        # The circular speeds are defined from the mean radial acceleration.
        # Angular radii are converted to kpc at the same distance as the solver.
        distance_mpc=19.4
        physical_kpc=np.asarray(radii)*np.pi/(180*3600)*distance_mpc*1000
        conversion=physical_kpc*3.0856775814913673e19/1e6
        speeds={}
        for model in ('b','q','h'):
            g=np.asarray([float(row[f'{model}_{r}_ms2']) for r in radii])
            assert (g>0).all()
            speeds[model]=(np.sqrt(g*conversion)*np.sin(inclination)).tolist()
        entries.append({'offset_deg':deg,'contrast_q_dex':float(row['qumond']),
                        'contrast_h_dex':float(row['nfw']),'contrast_gap_dex':float(row['gap']),
                        'los_kms':speeds})
    report['halo_cases'][f'{key[0]:+.2f},{key[1]:+.2f}']=entries
print(json.dumps(report,indent=2,allow_nan=False))
