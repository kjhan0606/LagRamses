#!/usr/bin/env python3
"""Prepare explicitly conditional lagRamses fixed-source tables; no simulation."""
import csv,hashlib,json,sys
from pathlib import Path
import numpy as np
base=Path('/gpfs/kjhan/RAR_QUMOND/analysis')
root=Path('/home/kjhan/BackUP/rar')
ann=base/'ngc7793_things_audit_1267643/results/annuli.csv'
sparc=root/'data/sparc/MassModels_Lelli2016c.mrt'
out=Path(sys.argv[1])
if out.exists(): raise SystemExit('refusing overwrite')
with ann.open() as f: rows=list(csv.DictReader(f))[:100]
obs=np.array([[float(v) for v in l.split()[1:]] for l in sparc.read_text().splitlines() if l.split() and l.split()[0]=='NGC7793'])
assert obs.shape==(46,9) and np.all(np.diff(obs[:,1])>0) and obs[-1,7]==0
rad=np.array([(float(x['r_lo_kpc'])+float(x['r_hi_kpc']))/2 for x in rows]); assert len(rad)==100
assert min(float(x['map_coverage_fraction']) for x in rows)>.95
pc=3.0856775814913673e18; solar=1.98847e33
unit_length=64e3*pc; unit_density=1e-24; factor=(solar/pc**2)/(unit_density*unit_length)
grid=np.linspace(0,25,2501); stars=np.interp(grid,obs[:,1],obs[:,7]*.5,left=obs[0,7]*.5,right=0)
out.mkdir(parents=True)
cases={}
for name,key in [('zero_filled','mean_positive_zero_filled'),('positive_only','mean_positive_only')]:
    vals=np.array([float(x[key] or 0) for x in rows]); assert np.all(vals>=0) and np.all(np.isfinite(vals))
    gas=np.interp(grid,rad,vals,left=vals[0],right=vals[-1])*(1.33/1.36)*np.clip((10-grid)/.5,0,1)
    assert np.all(gas>=0) and gas[-1]==0 and stars[-1]==0
    dest=out/name;dest.mkdir()
    for filename,array in [('star_profile_code.dat',stars),('hi_profile_code.dat',gas)]:
        with (dest/filename).open('w') as f:
            f.write(f'{len(grid)}\n')
            for x,y in zip(grid/64,array*factor):f.write(f'{x:.17e} {y:.17e}\n')
    meta={'scope':'conditional fixed-source profile; no gravity calculation, no validation against SPARC gas',
      'unit_length_cm':unit_length,'unit_density_g_cm3':unit_density,'surface_density_factor_per_msun_pc2':factor,
      'star_rows':len(grid),'gas_rows':len(grid),'stellar_ml':.5,'gas_helium_rescale':1.33/1.36,
      'star_exp_scaleheight_code':(.196*1.21**.633)/64,'gas_exp_scaleheight_code':.2/64,
      'gas_taper_start_code':23/64,'gas_taper_end_code':25/64,
      'gas_table_internal_taper_kpc':[9.5,10.0],
      'radial_contract':'piecewise-linear interpolation at 0.01 kpc, stellar constant inside first point and zero after last; gas constant inside first annulus, tapered 9.5-10 kpc',
      'vertical_contract':'candidate finite-cell average exp(-abs(z)/h)/(2h); solver must audit geometry, units and resolution before use',
      'limits':'mask cases share same map, neither calibrated; distances and inclination not marginalized; H2 unknown; initial tests are periodic static-source not cosmological',
      'inputs_sha256':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in (ann,sparc)}}
    (dest/'source_contract.json').write_text(json.dumps(meta,indent=2)+'\n')
    cases[name]={'gas_density_peak_msun_pc2':float(gas.max()),'gas_last_nonzero_kpc':float(grid[np.flatnonzero(gas)[-1]]),
                 'stellar_surface_peak_msun_pc2':float(stars.max())}
(out/'summary.json').write_text(json.dumps({'cases':cases,'taper_kpc':[9.5,10.0], 'box_kpc':64},indent=2)+'\n')
print(json.dumps(cases,indent=2))
