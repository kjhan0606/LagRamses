"""Rebuild fixed-source fields for a small global inclination change."""
from pathlib import Path
import os

s = Path('provenance/tools/ngc1672_outer_gas.py').read_text()
def change(old, new):
    global s
    assert s.count(old)==1, old
    s=s.replace(old,new)
change("rot = axes(np.rad2deg(np.arccos(g['q'])),g['pa_deg'])", """delta = float(os.environ['RAR_INCLINATION_OFFSET_DEG'])
assert np.isfinite(delta) and abs(delta)<=.5 and geometry=='phangs_geometry'
rot = axes(np.rad2deg(np.arccos(g['q']))+delta,g['pa_deg'])
print('global inclination offset deg',delta,flush=True)""")
change("    np.testing.assert_allclose(mass,g[field+'_within_radii_msun'],rtol=1e-9)",
       "    if delta==0: np.testing.assert_allclose(mass,g[field+'_within_radii_msun'],rtol=1e-9)")
change("if frames:\n    cases={'measured':cases['measured']}",
       "cases={'measured':cases['measured']}")
exec(compile(s, 'ngc1672_outer_gas_tilted', 'exec'), {'__name__':'__main__','os':os})
