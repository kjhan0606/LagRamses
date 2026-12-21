"""H I intensity-weighted first moments for a circular tilted-ring sky model."""
from pathlib import Path
import json
import sys

import numpy as np
from eso444_mhongoose_hi import load_maps
from eso_pair_sources import axes, positions, stars
from ic1954_beam import weights
from ic1954_blind import read
from ngc1672_warp import I0, tilt, intrinsic_positions
from ngc2403_external_halo import dm_v2, halo_parameters, halo_structure, M_PER_KPC

data, catalog, light = map(Path, sys.argv[1:4])
phot, = json.loads(light.read_text())
prior = json.loads(Path("comparison.json").read_text())
fit = json.loads(Path("fit.json").read_text())["warped_five"]
distance = prior["distance_mpc"]
angles = np.array(prior["angles_arcsec"])
row, = (entry for entry in read(catalog/"photometry.csv") if entry["object"]=="NGC1672")
center = stars(data/"mhongoose/dr3_s4g",row,distance,restore_edges=True)[0]
sky, intensity, meta = load_maps(data/"mhongoose/dr3_r05"/phot["id"],"r05_t00",
    source_label=int(phot["hi"]["source_mask_label"]), distance_mpc=distance)
geometry = phot["geometries"]["phangs_geometry"]
rotation = axes(np.rad2deg(I0),geometry["pa_deg"])
xy = positions(sky,center,rotation).T
beam = np.array([*meta["restoring_beam_arcsec"],meta["restoring_beam_pa_deg"]])
targets = np.stack([np.r_[angles,-angles], np.zeros(2*len(angles))], axis=1)
# First get the normalized geometric kernel on detected pixels. Apply the
# intensity, including its sign when requested, before forming the first moment.
kernel, pixels, keep = weights(xy,np.ones_like(intensity),rotation,beam,
                               return_mask=True,targets=targets)
intensity = intensity[keep]
qroot, hroot = [np.genfromtxt(Path(case)/"dense_fields.csv", delimiter=',', names=True)
                for case in ("flat","warped")]
grid = qroot["radius_arcsec"]
np.testing.assert_array_equal(grid,hroot["radius_arcsec"])
r = grid*np.pi/(180*3600)*distance*1000
q_speed = np.sqrt(qroot["qumond_ms2"]*r*M_PER_KPC/1.e6)
mass, conc = fit["m200_msun"], fit["c200"]
r200, _ = halo_structure(mass,0.)
n_speed = np.sqrt(hroot["newton_ms2"]*r*M_PER_KPC/1.e6 + dm_v2(r,mass,r200,conc))

def project(points, amplitude, speed):
    x,y = intrinsic_positions(points.T, amplitude)
    radius = np.hypot(x,y)
    assert radius.min() >= grid.min() and radius.max() <= grid.max()
    return np.interp(radius,grid,speed)*(x/radius)*np.sin(I0+tilt(radius,amplitude))

def folded(v):
    positive, negative = np.split(v,2)
    return (positive-negative)/2

q, h = project(pixels,0.,q_speed), project(pixels,.6175,n_speed)
point_q = folded(project(targets,0.,q_speed))
point_h = folded(project(targets,.6175,n_speed))
np.testing.assert_allclose(point_q,prior["qumond_kms"],atol=1.e-6,rtol=0)
if prior.get("mesh",768)==768:
    np.testing.assert_allclose(point_h-point_q,fit["residual_kms"],atol=1.e-6,rtol=0)
out = dict(mesh=prior.get("mesh",768), radii_arcsec=angles.tolist(), beam_major_minor_arcsec_pa_deg=beam.tolist(),
           sample_radii_arcsec=[int(grid.min()),int(grid.max())], grid_increment_arcsec=2,
           point_nfw_minus_qumond_kms=(point_h-point_q).tolist(), cases={})
for label, flux in (("positive_hi",np.maximum(intensity,0)),("signed_hi",intensity),
                    ("uniform_over_source_mask",np.ones_like(intensity))):
    norm = kernel @ flux
    assert np.all(norm>0)
    mean_q = kernel @ (flux*q)/norm
    mean_h = kernel @ (flux*h)/norm
    diff = mean_h-mean_q
    out["cases"][label] = dict(qumond_folded_kms=folded(mean_q).tolist(),
        nfw_folded_kms=folded(mean_h).tolist(), folded_difference_kms=folded(diff).tolist(),
        plus_difference_kms=diff[:len(angles)].tolist(), minus_difference_kms=(-diff[len(angles):]).tolist())
if "--fit" in sys.argv[4:]:
    from ngc1672_halo_bounds import refine
    limits = json.loads(Path("witness.json").read_text())["halo_mass_range_msun"]
    flux = np.maximum(intensity,0.)
    norm = kernel @ flux
    measured = out["cases"]["positive_hi"]
    q_beam = np.array(measured["qumond_folded_kms"])
    out["profiled_positive_hi"] = {}
    stellar_mass = phot["stellar"]["star_mass_msun"]
    nominal_mass, nominal_radius, nominal_c = halo_parameters(stellar_mass, 0., 0.)
    np.testing.assert_allclose(limits, [halo_parameters(stellar_mass, offset, 0.)[0]
                                        for offset in (.15, -.15)])
    out["photometric_halo"] = dict(stellar_mass_msun=stellar_mass, m200_msun=nominal_mass,
                                   c200=nominal_c)
    out["matched_source_positive_hi"] = {}
    for name, amp, bar in (("flat",0.,qroot),("warped",.6175,hroot)):
        # Each column is the folded beam response to unit circular speed at one radial knot.
        response = np.column_stack([folded((kernel @ (flux*project(pixels,amp,basis)))/norm)
                                    for basis in np.eye(len(grid))])
        assert response.min()>=0
        if name=="warped":
            np.testing.assert_allclose(response@n_speed,measured["nfw_folded_kms"],rtol=0,atol=1.e-10)
        else:
            np.testing.assert_allclose(response@q_speed,q_beam,rtol=0,atol=1.e-10)
        lower,upper,(v,m,c) = refine(bar["newton_ms2"],1.,r,q_beam,*limits,response=response)
        np.testing.assert_allclose(upper,np.max(np.abs(v-q_beam)),rtol=0,atol=1.e-9)
        out["profiled_positive_hi"][name] = dict(lower_kms=lower, upper_kms=upper,
                        m200_msun=m, c200=c, nfw_minus_qumond_kms=(v-q_beam).tolist())
        # Both gravity models now use the same 3D source and tilted-ring projection.
        same_q_speed = np.sqrt(bar["qumond_ms2"]*r*M_PER_KPC/1.e6)
        same_q = response @ same_q_speed
        explicit_q = folded((kernel @ (flux*project(pixels,amp,same_q_speed)))/norm)
        np.testing.assert_allclose(same_q, explicit_q, atol=1.e-10, rtol=0)
        nominal_speed = np.sqrt(bar["newton_ms2"]*r*M_PER_KPC/1.e6
                                + dm_v2(r,nominal_mass,nominal_radius,nominal_c))
        nominal_delta = response @ nominal_speed - same_q
        if name == "warped":
            lower,upper,(v,m,c) = refine(bar["newton_ms2"],1.,r,same_q,*limits,response=response)
        residual = v-same_q
        np.testing.assert_allclose(upper,np.max(np.abs(residual)),rtol=0,atol=1.e-9)
        assert lower <= np.max(np.abs(nominal_delta)) + 1.e-9
        out["matched_source_positive_hi"][name] = dict(
            qumond_folded_kms=same_q.tolist(), nominal_nfw_minus_qumond_kms=nominal_delta.tolist(),
            nominal_max_kms=float(np.max(np.abs(nominal_delta))), lower_kms=lower, upper_kms=upper,
            profiled_m200_msun=m, profiled_c200=c, profiled_nfw_minus_qumond_kms=residual.tolist())
        if "--shape-range" in sys.argv[4:]:
            from ngc1672_beam_shape import halo_ranges
            out["matched_source_positive_hi"][name]["shape_range"] = halo_ranges(
                bar["newton_ms2"], r, response, same_q, limits)
print(json.dumps(out,indent=2,allow_nan=False))
