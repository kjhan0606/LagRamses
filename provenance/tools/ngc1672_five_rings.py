"""Fit one common halo to five imaging predictions and recover the original fit."""
import json
from pathlib import Path
import numpy as np
from ngc1672_halo_bounds import refine
from ngc1672_warp import I0, tilt

data = json.loads(Path('comparison.json').read_text())
witness = json.loads(Path('witness.json').read_text())
bounds = witness['halo_mass_range_msun']
theta = np.array(data['angles_arcsec'])
r = theta*np.pi/(180*3600)*data['distance_mpc']*1000
q = np.array(data['qumond_kms'])
out = {}
for geometry, amp in [('flat',0.),('warped',.6175)]:
    field = np.genfromtxt(Path(geometry)/'ring_fields.csv', delimiter=',', names=True)
    np.testing.assert_array_equal(theta, field['radius_arcsec'])
    b = field['newton_ms2']
    proj = np.sin(I0+tilt(theta,amp))
    old = witness['cases']['flat' if geometry=='flat' else 'candidate']
    for name, idx in [('three',slice(None,None,2)), ('five',slice(None))]:
        low, high, (v, m, c) = refine(b[idx], proj[idx], r[idx], q[idx], *bounds)
        np.testing.assert_allclose(high,max(abs(v-q[idx])),rtol=0,atol=1.e-8)
        if name=='three':
            np.testing.assert_allclose([low,high],old['best_maximum_mismatch_bounds_kms'],rtol=0,atol=1.e-6)
        out[geometry+'_'+name] = dict(lower_kms=low,upper_kms=high,m200_msun=m,c200=c,
                                        residual_kms=(v-q[idx]).tolist())
    assert out[geometry+'_five']['upper_kms'] >= out[geometry+'_three']['lower_kms']
print(json.dumps(out,indent=2,allow_nan=False))
