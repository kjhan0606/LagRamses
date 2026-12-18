"""Illustrate how a local inclination error changes a three-ring contrast."""
import csv
import json
import numpy as np

r = np.array([120., 152., 184.])
t = np.log(r[1]/r[0])/np.log(r[2]/r[0])
w = np.array([t-1., 1., -t])
np.testing.assert_allclose(w.sum(), 0, atol=1e-15)
i = np.deg2rad(42.6)  # PHANGS-ALMA nominal geometry used in the force run
rows = list(csv.DictReader(open('bounds.csv', newline='')))
rows = [x for x in rows if x['geometry']=='phangs_geometry']
assert len(rows)==25
out = {'reference_inclination_deg':42.6,
       'assumption':'Only the true middle-ring inclination differs from the common adopted inclination; circular rotation and fixed angular apertures.',
       'results':{}}
# A common multiplicative velocity error cancels exactly in this contrast.
np.testing.assert_allclose(w @ np.full(3, 2*np.log10(np.sin(i+0.1)/np.sin(i))), 0, atol=1e-15)
for row in rows:
    gap = max(float(row['min_gap_lower']), -float(row['max_gap_upper']), 0.)
    upper = np.arcsin(np.sin(i)*10**(gap/2)) - i
    lower = np.arcsin(np.sin(i)*10**(-gap/2)) - i
    np.testing.assert_allclose(2*np.log10(np.sin(i+upper)/np.sin(i)),gap,atol=2e-15)
    np.testing.assert_allclose(2*np.log10(np.sin(i+lower)/np.sin(i)),-gap,atol=2e-15)
    out['results'].setdefault(row['grid'],[]).append({'case':row['case'],
       'conservative_gap_dex':gap, 'positive_tilt_deg':float(np.rad2deg(upper)),
       'negative_tilt_deg':float(np.rad2deg(lower))})
print(json.dumps(out,indent=2,allow_nan=False))
