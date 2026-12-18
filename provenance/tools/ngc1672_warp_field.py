"""Run the imaging-based field solver for a smooth warped stellar and gas disc."""
from pathlib import Path
import os

s=Path('provenance/tools/ngc1672_outer_gas.py').read_text()
def change(old,new):
    global s
    assert s.count(old)==1, old
    s=s.replace(old,new)
change('from mhongoose_dr3_photometry import co_support, co_map', '''from mhongoose_dr3_photometry import co_support, co_map
from ngc1672_warp import warped_positions, add_disc, sample_warp
import os
amplitude=float(os.environ['RAR_WARP_AMPLITUDE_DEG'])
assert np.isfinite(amplitude) and abs(amplitude)<=.5
flat_positions=positions
def positions(sky,origin,rotation):
    return warped_positions(flat_positions(sky,origin,rotation),amplitude)
flat_sample=sample
def sample(force,radii,geometry):
    if amplitude==0:
        return flat_sample(force,radii,geometry)
    return sample_warp(force,radii,box,scale,amplitude,
        geometry['unit_length_cm']/(100*UNITS_TIME_S**2)),np.zeros(2)''')
old='''        dz = box/n/h
        weights = .5*np.exp(-z*dz)*(-np.expm1(-dz))
        rho += plane[:,:,None]*(n**3/unit)*weights
        if diagnostics is not None and h==.30:
            stellar_weights=weights'''
new='''        dz = box/n/h
        weights = .5*np.exp(-z*dz)*(-np.expm1(-dz))
        if amplitude==0:
            rho += plane[:,:,None]*(n**3/unit)*weights
        else:
            add_disc(rho,plane,h,box,scale,amplitude,n**3/unit)
        if diagnostics is not None and h==.30:
            stellar_weights=weights'''
change(old,new)
change("    np.testing.assert_allclose(mass,g[field+'_within_radii_msun'],rtol=1e-9)",
       "    if amplitude==0: np.testing.assert_allclose(mass,g[field+'_within_radii_msun'],rtol=1e-9)")
change("if frames:\n    cases={'measured':cases['measured']}", "cases={'measured':cases['measured']}")
exec(compile(s,'ngc1672_outer_gas_warped','exec'),{'__name__':'__main__','box':192.})
