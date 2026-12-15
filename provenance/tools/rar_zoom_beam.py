"""Common disc beam diagnostic for native gas and fixed-source gravity."""
import numpy as np
from scipy.sparse import csr_matrix

from ngc1744_beam_null import beam_weights
from rar_zoom_octants import velocity_bend
from ramses_snapshot_units import M_PER_KPC


def slab_heights(heights):
    heights = np.asarray(heights,float)
    if (heights.ndim!=1 or len(heights)<3 or not np.isfinite(heights).all()
            or not np.all(np.diff(heights)>0) or 0. not in heights
            or not np.allclose(heights,-heights[::-1],rtol=1e-12,atol=0)):
        raise ValueError("Require symmetric increasing heights including the midplane")
    return heights


def measure(r, phi, view, density, los, cells, fields, *, heights=None, cylindrical=None):
    """Use the same physical sky covariance and gas density for every model."""
    r,phi = np.asarray(r),np.asarray(phi)
    idx = view["indices"]
    inc = np.deg2rad(view["inclination_deg"])
    cov = np.asarray(view["beam_cov_kpc2"],float)
    if (cov.shape!=(2,2) or not np.isfinite(cov).all() or not np.array_equal(cov,cov.T)
            or np.linalg.eigvalsh(cov)[0]<=0 or not 0<inc<np.pi/2):
        raise ValueError("Invalid sky beam or inclination")
    shape = (len(r),len(phi))
    if heights is not None:
        heights = slab_heights(heights)
        shape = (len(heights),)+shape
    if (len(phi)%8 or not np.allclose(phi,np.arange(len(phi))*2*np.pi/len(phi))
            or r[0]<=0 or not np.all(np.diff(r)>0) or density.shape!=shape
            or not np.all(np.isfinite(density)&(density>0)) or los.shape!=shape
            or not np.isfinite(los).all() or cells.shape!=shape+(2,)):
        raise ValueError("Invalid disc samples")
    # Bound the deprojected footprint by its longest principal radius.
    deproj = np.diag([1.,1./np.cos(inc)])
    reach = 5*np.sqrt(np.linalg.eigvalsh(deproj@cov@deproj)[-1])
    if heights is not None:
        reach += np.max(abs(heights))*np.tan(inc)
    if r[idx[0]]-reach<=r[0] or r[idx[-1]]+reach>=r[-1]:
        raise ValueError("Extend radial sampling to contain the five-sigma beam")
    xy = r[:,None,None]*np.stack([np.cos(phi),np.sin(phi)*np.cos(inc)],axis=1)
    covered = np.flatnonzero((r-reach>r[0]) & (r+reach<r[-1]))
    targets = xy[covered,::len(phi)//8]
    # Trapezoid quadrature in polar area. Projection contributes a common factor.
    area = r*np.gradient(r)
    area[[0,-1]] *= .5
    flux = density*area[:,None]
    if heights is not None:
        # Sky minor axis = disc minor axis cos(i) minus normal sin(i).
        xy = xy[None]-heights[:,None,None,None]*np.array([0.,np.sin(inc)])
        dz = np.gradient(heights)
        dz[[0,-1]] *= .5
        flux *= dz[:,None,None]
    w,valid = beam_weights(xy.reshape(-1,2),flux.ravel(),targets,cov,cutoff=5.)
    if not valid.all():
        raise ValueError("Missing beam apertures")
    # Recover the first cosine harmonic separately from the alternating
    # octant statistic. Retain incomplete apertures as null entries.
    all_weights = w
    selected = (8*np.searchsorted(covered,idx)[:,None]+np.arange(8)).ravel()
    w = all_weights[selected]
    cosine = np.cos(np.arange(8)*np.pi/4)
    def harmonic(samples):
        samples = samples.reshape(-1,8)
        numerator = samples @ cosine
        # Suppress roundoff when opposite sectors cancel a bulk velocity.
        bound = 16*np.finfo(float).eps*(abs(samples) @ abs(cosine))
        return np.where(abs(numerator)<=bound,0.,numerator)/(4*np.sin(inc))

    profiles = dict(radii_kpc=r.tolist(),covered_indices=covered.tolist(),
                    point_kms={},convolved_kms={})
    def record(name,velocity,bad=None):
        point = velocity if heights is None else velocity[len(heights)//2]
        raw = harmonic(point[:,::len(phi)//8])
        blurred = harmonic(all_weights @ velocity.ravel())
        missing = np.zeros(len(r),bool)
        contaminated = np.zeros(len(covered),bool)
        if bad is not None:
            plane = bad if heights is None else bad[len(heights)//2]
            missing = plane[:,::len(phi)//8].any(axis=1)
            contaminated = ((all_weights @ bad.ravel().astype(float))>0).reshape(-1,8).any(axis=1)
        profiles["point_kms"][name] = [None if b else float(v) for v,b in zip(raw,missing)]
        values = [None]*len(r)
        for i,v,b in zip(covered,blurred,contaminated):
            if not b:
                values[i] = float(v)
        profiles["convolved_kms"][name] = values
    record("gas",los)
    # A single AMR leaf can contribute to multiple quadrature samples.
    _,group = np.unique(cells.reshape(-1,2),axis=0,return_inverse=True)
    by_leaf = all_weights@csr_matrix((np.ones(group.size),(np.arange(group.size),group)))
    neff = 1./np.asarray(by_leaf.power(2).sum(axis=1)).ravel()
    profiles["effective_leaves_by_covered_ring"] = neff.reshape(-1,8).tolist()
    neff = neff[selected]
    used = np.unique(w.indices)
    def project(v):
        return velocity_bend(r[idx],(w@v.ravel()).reshape(3,8))
    models = {"gas":project(los)}
    for key,field in fields.items():
        g = np.asarray(field)
        if g.shape!=shape or not np.isfinite(g).all():
            raise ValueError("Invalid acceleration array")
        v = np.sqrt(np.maximum(g,0.)*r[:,None]*M_PER_KPC)/1000
        velocity = v*np.cos(phi)*np.sin(inc)
        record(key,velocity,g<=0)
        models[key] = None if np.any(g.ravel()[used]<=0) else project(velocity)
    def gap(a,b):
        if models[a] is not None and models[b] is not None:
            return models[a]["bend_kms"]-models[b]["bend_kms"]
    streaming = None
    if cylindrical is not None:
        streaming = third_mode(r,phi,idx,inc,cylindrical,los,np.asarray(fields["native"]),w)
    sigma_min = np.sqrt(np.linalg.eigvalsh(cov)[0])
    return dict(first_harmonic=profiles,max_radial_step_over_sigma=float(np.diff(r).max()/sigma_min),
                max_arc_step_over_sigma=float(2*np.pi*r[-1]/len(phi)/sigma_min),
                weight="midplane_density_times_area" if heights is None else "gas_density_times_volume",
                max_height_step_over_sigma=None if heights is None else
                    float(np.diff(heights).max()*np.sin(inc)/sigma_min),
                cutoff_sigma=5.,native_streaming=streaming,
                effective_leaves=neff.reshape(3,8).tolist(),models=models,
                q_minus_full_kms=gap("qumond","halo"),qumond_minus_gas_kms=gap("qumond","gas"),
                full_minus_native_kms=gap("halo","native"),gas_minus_native_kms=gap("gas","native"))


def third_mode(r,phi,idx,inc,cylindrical,los,g,weights):
    """Separate intrinsic m=3 in-plane departures from local native circular support."""
    if cylindrical.shape!=los.shape+(3,) or not np.isfinite(cylindrical).all():
        raise ValueError("Invalid cylindrical velocities")
    vr,vt,vz = np.moveaxis(cylindrical,-1,0)
    sr,st = np.sin(inc)*np.sin(phi),np.sin(inc)*np.cos(phi)
    vertical = vz*np.cos(inc)
    np.testing.assert_allclose(vr*sr+vt*st+vertical,los,atol=1e-9,rtol=1e-12)
    if len(phi)<16:
        return dict(status="undersampled_azimuth")
    # Fourier coefficients require complete rings even outside the illuminated sectors.
    used = np.zeros(g.size,bool)
    used[weights.indices] = True
    active = used.reshape(g.shape).any(axis=-1)
    mid = () if g.ndim==2 else (len(g)//2,)
    active[mid+(idx,)] = True
    bad = active & (g<=0).any(axis=-1)
    if bad.any():
        return dict(status="nonpositive_native_ring",indices=np.argwhere(bad).tolist())
    circular = np.sqrt(np.maximum(g,0.)*r[:,None]*M_PER_KPC)/1000
    phase = np.exp(3j*phi)
    def component(v):
        coeff = 2*np.mean(v*phase.conj(),axis=-1)
        return coeff,np.real(coeff[...,None]*phase)
    u,ru = component(vr)
    v,tv = component(vt-circular)
    mode = ru*sr+tv*st
    total = los-circular*st
    def project(values):
        return velocity_bend(r[idx],(weights@values.ravel()).reshape(3,8))
    pieces = dict(m3=project(mode),vertical=project(vertical),
                  remaining_in_plane=project(total-mode-vertical),total=project(total))
    for key in ("alternating_kms","bend_kms"):
        np.testing.assert_allclose(sum(np.asarray(pieces[k][key]) for k in
                                   ("m3","vertical","remaining_in_plane")),
                                   pieces["total"][key],atol=1e-9,rtol=1e-12)
    rms = np.sqrt((abs(u)**2+abs(v)**2)/2)
    knots = mid+(idx,)
    def coefficients(c):
        return np.column_stack([c[knots].real,c[knots].imag]).tolist()
    return dict(status="ok",radial_real_imag_kms=coefficients(u),
                tangential_real_imag_kms=coefficients(v),
                midplane_ring_rms_kms=rms[knots].tolist(),
                midplane_knot_rms_kms=float(np.sqrt(np.mean(rms[knots]**2))),
                peak_sampled_ring_rms_kms=float(rms[active].max()),projected=pieces)
