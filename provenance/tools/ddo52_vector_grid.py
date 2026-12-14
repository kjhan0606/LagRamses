"""DDO 52 mid-plane field and local vector response at fixed physical radii."""
import csv
from itertools import product

import numpy as np

from ddo154_hi_force import write_csv
from ddo52_fixed_field import (A0_CGS, AZIMUTH_SELECTIONS, PRIMARY, REDUCTIONS, RESULTS, M_PER_KPC,
                              UNITS_TIME_S, azimuthal_medians, density_reference, disc_plane_force_components,
                              discrete_reference, sha256)
from ddo52_local_response import MESHES
from ddo52_vector_response import responses

COUNTS = (64, 256, 1024)
BASE = RESULTS / "ddo52_vector_1746290" / "curvature.csv"
GAP = "field_minus_vector_dex"


def sample(path, masses, source, mesh, radii):
    density = density_reference(path, source, mesh, masses)
    factor = source["unit_length_cm"] / (100 * UNITS_TIME_S**2)
    newton, qumond = discrete_reference(density, 1 / mesh, A0_CGS * UNITS_TIME_S**2 / source["unit_length_cm"])
    inward, tangent = disc_plane_force_components(newton, radii, source, nphi=COUNTS[-1])
    field, _ = disc_plane_force_components(qumond, radii, source, nphi=COUNTS[-1])
    centres = [centre_vector(force)*factor for force in (newton,qumond)]
    return tuple(a * factor for a in (inward, tangent, field)), centres


def centre_vector(force):
    # Trilinear interpolation at the origin of an even cell-centred cube.
    n = force.shape[1]
    if n%2 or force.shape!=(3,n,n,n):
        raise ValueError("Expected even Cartesian force cube")
    mid = slice(n//2-1,n//2+1)
    return force[:,mid,mid,mid].mean(axis=(1,2,3))


def frame_test(arrays, centres, radii, inclination):
    phi = np.arange(8)*np.pi/4
    unit = np.stack([np.cos(phi),np.sin(phi),np.zeros(8)])
    b,q = [a[:,::COUNTS[-1]//8]+c@unit for a,c in zip((arrays[0],arrays[2]),centres,strict=True)]
    if not np.isfinite([b,q]).all():
        raise ValueError("Invalid centre-relative samples")
    result = {f"{model}_centre_{axis}_m_s2":v for model,c in zip(("b","q"),centres)
              for axis,v in zip("xyz",c)}
    result.update(q_min_m_s2=q.min(),relative_lo_kms=None,relative_hi_kms=None)
    if np.all(q>0):
        bounds = four_diameters(radii,inclination,b,q)
        result["relative_lo_kms"],result["relative_hi_kms"] = alternating_bend(radii,bounds)
    return result


def axis_fit(radii_kpc, inclination_deg, baryons, field, *, drift_kms=None):
    """Best common systemic offset for circular major-axis velocity pairs.

    Inputs are inward accelerations in SI ordered by radius and then (+,-).
    The half range is a lower bound unless the mass witness is admissible.
    """
    r = np.asarray(radii_kpc, dtype=float)
    b, q = np.asarray(baryons), np.asarray(field)
    if (r.ndim != 1 or not r.size or not np.isfinite(r).all() or r[0] <= 0
            or np.any(np.diff(r) <= 0) or not 0 < inclination_deg <= 90
            or b.shape != (len(r), 2) or q.shape != b.shape
            or not np.isfinite([b, q]).all() or np.any(q <= 0)):
        raise ValueError("Invalid circular pair geometry or forces")
    scale = np.sin(np.deg2rad(inclination_deg)) * np.sqrt(r*M_PER_KPC) / 1000
    # V_stream^2 = R g - V_AD^2. Apply one shared correction per ring
    # to both sides and both gravity laws before optimising the halo.
    if drift_kms is not None:
        drift = np.asarray(drift_kms, dtype=float)
        if drift.shape != r.shape or not np.isfinite(drift).all() or np.any(drift < 0):
            raise ValueError("Invalid pressure support")
        support = (drift*1000)**2/(r*M_PER_KPC)
        if np.any(support[:, None] >= q):
            raise ValueError("Nonpositive QUMOND streaming speed squared")
        b = b-support[:, None]
        q = q-support[:, None]
    target = np.sqrt(q)
    speed_sum = target.sum(axis=1)
    speed_diff = (b[:, 0]-b[:, 1])/speed_sum
    speeds = np.column_stack((speed_sum+speed_diff, speed_sum-speed_diff))/2
    if np.any(speeds < 0):
        raise ValueError("No nonnegative pair matching the velocity separation")
    halo = speeds[:, 0]**2-b[:, 0]
    shifts = (target[:, 0]-speeds[:, 0])*scale
    centre = (shifts.max()+shifts.min())/2
    return dict(flow_kms=(shifts-centre)/np.sin(np.deg2rad(inclination_deg)), shift_kms=shifts, systemic_kms=centre, lower_kms=np.ptp(shifts)/2,
                halo_m_s2=halo, attained=bool(np.all(halo >= 0) and np.all(np.diff(r*r*halo) >= 0)))


def annular_flow(radius, theta, centres, width, amplitudes):
    """Solenoidal in-plane perturbation for a uniform sheet, angles in radians.

    The stream function is -A (R-Rj) (1-x^2)^3 cos(theta) on each annulus.
    Returns radial and azimuthal velocities in the units of amplitudes.
    """
    r, phi = np.broadcast_arrays(np.asarray(radius, float), np.asarray(theta, float))
    c, a = np.asarray(centres, float), np.asarray(amplitudes, float)
    if (c.ndim != 1 or not c.size or c.shape != a.shape or not np.isfinite([c,a]).all()
            or not np.isfinite([r,phi]).all() or np.any(r<0) or not 0 < width < c[0]
            or np.any(np.diff(c) < 2*width)):
        raise ValueError("Invalid or overlapping flow annuli")
    vr, vt = np.zeros_like(r), np.zeros_like(r)
    for centre, amplitude in zip(c, a, strict=True):
        mask = abs(r-centre) < width
        x = (r[mask]-centre)/width
        vr[mask] = amplitude*width*x*(1-x*x)**3*np.sin(phi[mask])/r[mask]
        vt[mask] = amplitude*(1-x*x)**2*(1-7*x*x)*np.cos(phi[mask])
    return vr, vt


def alternating(velocity):
    """Signed fourth harmonic on eight equally spaced point samples."""
    u = np.asarray(velocity, float)
    if u.ndim == 0 or u.shape[-1] != 8 or not np.isfinite(u).all():
        raise ValueError("Need eight finite velocities per ring starting on the major axis")
    return np.mean(u * (-1.)**np.arange(8), axis=-1)


def four_diameters(radii, inclination_deg, baryons, field):
    """Enclose the alternating velocity for every inward centred spherical halo."""
    r = np.asarray(radii, float)
    b, q = np.asarray(baryons, float), np.asarray(field, float)
    if (r.ndim != 1 or not len(r) or not np.isfinite(r).all() or np.any(r <= 0)
            or b.shape != (len(r),8) or b.shape != q.shape or not np.isfinite([b,q]).all()
            or not 0 < inclination_deg <= 90 or np.any(q <= 0)):
        raise ValueError("Invalid point geometry or acceleration")
    cosine = np.array([1., np.sqrt(.5), 0., -np.sqrt(.5)])
    scale = np.sin(np.deg2rad(inclination_deg))*np.sqrt(r*M_PER_KPC)/1000
    def terms(g):
        return (np.sqrt(g[:,:4])-np.sqrt(g[:,4:]))*cosine*(-1.)**np.arange(4)*scale[:,None]/8
    # Each signed pair term moves monotonically towards zero with added halo.
    # Mixed signs give a conservative interval, exact for a common sign.
    at_floor = terms(b+np.maximum(0.,-b.min(axis=1,keepdims=True)))
    lo = np.minimum(0.,at_floor).sum(axis=1)
    hi = np.maximum(0.,at_floor).sum(axis=1)
    target = terms(q).sum(axis=1)
    return dict(alt_qumond_kms=target, alt_halo_lo_kms=lo, alt_halo_hi_kms=hi,
                alt_gap_kms=np.maximum(0.,np.maximum(lo-target,target-hi)))


def alternating_bend(radii, octants):
    """Signed QUMOND minus halo bend, allowing arbitrary mass at each ring."""
    r = np.asarray(radii,float)
    if r.shape != (3,) or not np.isfinite(r).all() or r[0]<=0 or np.any(np.diff(r)<=0):
        raise ValueError("Three increasing positive radii required")
    w = np.log(r[1]/r[0])/np.log(r[2]/r[0])
    coeff = np.array([w-1,1,-w])
    low = coeff*(octants["alt_qumond_kms"]-octants["alt_halo_hi_kms"])
    high = coeff*(octants["alt_qumond_kms"]-octants["alt_halo_lo_kms"])
    return np.minimum(low,high).sum(), np.maximum(low,high).sum()


def third_mode_cost(radii, inclination_deg, octants):
    """Bracket the minimum differential RMS over common inward halo accelerations per ring."""
    lo,hi = alternating_bend(radii,octants)
    r = np.asarray(radii,float)
    if not 0<inclination_deg<=90:
        raise ValueError("Invalid inclination")
    t = np.log(r[1]/r[0])/np.log(r[2]/r[0])
    w = np.array([t-1.,1.,-t])
    sine = np.sin(np.deg2rad(inclination_deg))
    # At the smallest admissible halo acceleration each signed pair
    # takes its nonzero endpoint. Sum the two endpoint sums to recover F.
    floor_gap = octants["alt_qumond_kms"]-octants["alt_halo_hi_kms"]-octants["alt_halo_lo_kms"]
    floor_flow = floor_gap/sine
    scale = np.sqrt(3.)*sine*np.linalg.norm(w)
    return dict(bend_cost_lo_kms=max(0.,lo,-hi)/scale,
                bend_cost_hi_kms=abs(w@floor_gap)/scale,
                rings_cost_lo_kms=np.linalg.norm(octants["alt_gap_kms"])/(sine*np.sqrt(3.)),
                rings_cost_hi_kms=np.linalg.norm(floor_flow)/np.sqrt(3.),
                floor_flow_kms=floor_flow)


def sector_bound(baryons, field):
    """Minimise the maximum absolute sector error over inward halo accelerations."""
    b, q = np.asarray(baryons), np.asarray(field)
    if b.shape != q.shape or b.ndim != 2 or b.shape[0] != 2 or not np.isfinite([b, q]).all():
        raise ValueError("Expected two finite sector medians per ring")
    excess = q - b
    halo = np.maximum(0., excess.mean(axis=0))
    return excess[0] - excess[1], halo, np.max(np.abs(excess - halo), axis=0)


def sector_rows(arrays):
    for count in COUNTS:
        step = COUNTS[-1] // count
        b, q = [azimuthal_medians(a[:, ::step])[1:] for a in (arrays[0], arrays[2])]
        gap, halo, error = sector_bound(b, q)
        for j, radius in enumerate(PRIMARY):
            yield dict(nphi=count, angle_arcsec=radius,
                       baryon_diff_m_s2=b[0,j]-b[1,j], qumond_diff_m_s2=q[0,j]-q[1,j],
                       excess_diff_m_s2=gap[j], best_halo_m_s2=halo[j], min_max_error_m_s2=error[j])


def sweep(arrays):
    for a in arrays:
        if a.shape != (len(PRIMARY), COUNTS[-1]) or not np.isfinite(a).all():
            raise ValueError("Incomplete azimuthal force grid")
    for count in COUNTS:
        stride = COUNTS[-1] // count
        for row in responses(*(a[:, ::stride] for a in arrays)):
            yield dict(nphi=count, **row)


def summarize(rows, baseline):
    grid = {(r["weighting"], r["selection"], r["mesh"], r["nphi"]): r for r in rows}
    if len(grid) != len(rows) or set(grid) != set(product(REDUCTIONS, AZIMUTH_SELECTIONS, MESHES, COUNTS)):
        raise ValueError("Incomplete or duplicated vector grid")
    refs = {(r["weighting"], r["selection"]): r for r in baseline}
    if len(refs) != len(baseline) or set(refs) != set(product(REDUCTIONS, AZIMUTH_SELECTIONS)):
        raise ValueError("Invalid compiled baseline")
    result = []
    for (weighting, selection), ref in refs.items():
        def get(mesh, count):
            return grid[weighting, selection, mesh, count]
        for k in ("scalar_dex", "vector_dex", "field_dex", "vector_minus_scalar_dex", GAP):
            np.testing.assert_allclose(get(256, 64)[k], float(ref[k]), rtol=0, atol=1e-11, equal_nan=False)
        for axis, fixed, values in (
            ("mesh", COUNTS, lambda c: [get(m, c)[GAP] for m in MESHES]),
            ("nphi", MESHES, lambda m: [get(m, c)[GAP] for c in COUNTS]),
        ):
            for level in fixed:
                a, b, c = values(level)
                if not np.isfinite([a, b, c]).all():
                    raise ValueError("Nonfinite field difference")
                result.append(dict(weighting=weighting, selection=selection, varied=axis,
                                   fixed_count=level, low_dex=a, middle_dex=b, high_dex=c,
                                   first_change_dex=b-a, last_change_dex=c-b,
                                   same_sign=min(a, b, c) > 0 or max(a, b, c) < 0))
    return result


def run(output, inputs, mass_map):
    if sha256(BASE) != "279d2f57800402017052548078f0099c4b1aa35f6bb0cde15c158ea9008bb0f4":
        raise ValueError("Expected Grammar 1746290")
    metadata, source, _, angles, radii, primary = inputs
    np.testing.assert_array_equal(angles[primary], PRIMARY)
    rows, sectors, axes, frames = [], [], [], []
    for weighting in REDUCTIONS:
        path, stars, gas = mass_map(metadata, weighting)
        for mesh in MESHES:
            arrays, centres = sample(path, [stars, gas], source, mesh, radii[primary])
            rows.extend(dict(weighting=weighting, mesh=mesh, **row) for row in sweep(arrays))
            sectors.extend(dict(weighting=weighting, mesh=mesh, **r) for r in sector_rows(arrays))
            pair = [a[:, [0, COUNTS[-1]//2]] for a in (arrays[0], arrays[2])]
            fit = axis_fit(radii[primary], metadata["geometry"]["inclination_deg"], *pair)
            # The separation divided by the signed projection gives the speed sum.
            # The matching halo is independent of the common projection factor.
            diagonal = [a[:, [COUNTS[-1]//8, 5*COUNTS[-1]//8]] for a in (arrays[0], arrays[2])]
            h45 = axis_fit(radii[primary], metadata["geometry"]["inclination_deg"],
                           *diagonal)["halo_m_s2"]
            octants = four_diameters(radii[primary], metadata["geometry"]["inclination_deg"],
                                     arrays[0][:,::COUNTS[-1]//8], arrays[2][:,::COUNTS[-1]//8])
            lower, upper = alternating_bend(radii[primary], octants)
            cost = third_mode_cost(radii[primary],metadata["geometry"]["inclination_deg"],octants)
            flow = cost.pop("floor_flow_kms")
            frames.append(dict(weighting=weighting,mesh=mesh,box_lo_kms=lower,box_hi_kms=upper,**cost,
                               **frame_test(arrays, centres, radii[primary], metadata["geometry"]["inclination_deg"])))
            for j, angle in enumerate(PRIMARY):
                axes.append(dict(weighting=weighting, mesh=mesh, angle_arcsec=angle,
                                 alt_bend_lo_kms=lower, alt_bend_hi_kms=upper,
                                 halo45_m_s2=h45[j],floor_m3_flow_kms=flow[j],
                                 flow_kms=fit["flow_kms"][j] if fit["attained"] else None,
                                 shift_kms=fit["shift_kms"][j], halo_m_s2=fit["halo_m_s2"][j],
                                 systemic_kms=fit["systemic_kms"], lower_kms=fit["lower_kms"],
                                 attained=fit["attained"], **{k:v[j] for k,v in octants.items()}))
    with BASE.open() as stream:
        drift = summarize(rows, list(csv.DictReader(stream)))
    write_csv(output / "frames.csv", frames)
    write_csv(output / "axis_fit.csv", axes)
    write_csv(output / "sector_bounds.csv", sectors)
    write_csv(output / "vector_grid.csv", rows)
    write_csv(output / "vector_drift.csv", drift)
