"""Common disc beam diagnostic for native gas and fixed-source gravity."""
import numpy as np
from scipy.sparse import csr_matrix, vstack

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


def harmonic(samples,angles,inc):
    """First cosine coefficient for complete equally spaced LOS samples."""
    cosine = np.cos(angles)
    numerator = samples @ cosine
    bound = 2*len(angles)*np.finfo(float).eps*(abs(samples) @ abs(cosine))
    return np.where(abs(numerator)<=bound,0.,numerator)/(len(angles)*.5*np.sin(inc))


def disc_profiles(r,phi,inc,covered,point,blurred):
    def encode(v):
        return [float(x) if np.isfinite(x) else None for x in harmonic(v,phi,inc)]
    profiles = dict(azimuth_count=len(phi),radii_kpc=r.tolist(),covered_indices=covered.tolist(),
                    point_kms={},convolved_kms={})
    for name,samples in point.items():
        profiles["point_kms"][name] = encode(samples)
        values = [None]*len(r)
        for i,value in zip(covered,encode(blurred[name]),strict=True):
            values[i] = value
        profiles["convolved_kms"][name] = values
    return profiles


def beam_coverage(r,view,heights=None):
    """Full radial footprint, independent of gas density and velocities."""
    r = np.asarray(r,float)
    idx = view["indices"]
    inc = np.deg2rad(view["inclination_deg"])
    cov = np.asarray(view["beam_cov_kpc2"],float)
    if (cov.shape!=(2,2) or not np.isfinite(cov).all() or not np.array_equal(cov,cov.T)
            or np.linalg.eigvalsh(cov)[0]<=0 or not 0<inc<np.pi/2):
        raise ValueError("Invalid sky beam or inclination")
    # Bound the deprojected footprint by its longest principal radius.
    deproj = np.diag([1.,1./np.cos(inc)])
    reach = 5*np.sqrt(np.linalg.eigvalsh(deproj@cov@deproj)[-1])
    if heights is not None:
        reach += np.max(abs(heights))*np.tan(inc)
    if r[idx[0]]-reach<=r[0] or r[idx[-1]]+reach>=r[-1]:
        raise ValueError("Extend radial sampling to contain the five-sigma beam")
    covered = np.flatnonzero((r-reach>r[0]) & (r+reach<r[-1]))
    return covered


def measure(r, phi, view, density, los, cells, fields, *, heights=None, cylindrical=None):
    """Use the same physical sky covariance and gas density for every model."""
    r,phi = np.asarray(r),np.asarray(phi)
    idx = view["indices"]
    inc = np.deg2rad(view["inclination_deg"])
    cov = np.asarray(view["beam_cov_kpc2"],float)
    shape = (len(r),len(phi))
    if heights is not None:
        heights = slab_heights(heights)
        shape = (len(heights),)+shape
    if (len(phi)%8 or not np.allclose(phi,np.arange(len(phi))*2*np.pi/len(phi))
            or r[0]<=0 or not np.all(np.diff(r)>0) or density.shape!=shape
            or not np.all(np.isfinite(density)&(density>0)) or los.shape!=shape
            or not np.isfinite(los).all() or cells.shape!=shape+(2,)):
        raise ValueError("Invalid disc samples")
    covered = beam_coverage(r,view,heights)
    xy = r[:,None,None]*np.stack([np.cos(phi),np.sin(phi)*np.cos(inc)],axis=1)
    targets = xy[covered]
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
    velocities = {"gas":los}
    bad = {}
    for key,field in fields.items():
        g = np.asarray(field)
        if g.shape!=shape or not np.isfinite(g).all():
            raise ValueError("Invalid acceleration array")
        v = np.sqrt(np.maximum(g,0.)*r[:,None]*M_PER_KPC)/1000
        velocities[key] = v*np.cos(phi)*np.sin(inc)
        bad[key] = g<=0

    # Reuse every aperture for all models. Bound the number of simultaneous
    # targets so a thick disc does not require one huge sparse kernel.
    step = len(phi)//8
    octants = []
    point,blurred = {},{}
    for key,v in velocities.items():
        plane = v if heights is None else v[len(heights)//2]
        point[key] = plane.astype(float,copy=True)
        if key in bad:
            mask = bad[key] if heights is None else bad[key][len(heights)//2]
            point[key][mask] = np.nan
        blurred[key] = np.empty(targets.shape[:2])
    batch = max(1,1024//len(phi))
    for start in range(0,len(covered),batch):
        block = slice(start,start+batch)
        weights,valid = beam_weights(xy.reshape(-1,2),flux.ravel(),targets[block],cov,cutoff=5.)
        if not valid.all():
            raise ValueError("Missing beam apertures")
        octants.append(weights[::step])
        for key,v in velocities.items():
            speeds = weights @ v.ravel()
            if key in bad:
                speeds[(weights @ bad[key].ravel())>0] = np.nan
            blurred[key][block] = speeds.reshape(-1,len(phi))
    profiles = disc_profiles(r,phi[::step],inc,covered,
                             {k:v[:,::step] for k,v in point.items()},
                             {k:v[:,::step] for k,v in blurred.items()})
    if step>1:
        profiles["all_angles"] = disc_profiles(r,phi,inc,covered,point,blurred)
    all_weights = vstack(octants,format="csr")
    selected = (8*np.searchsorted(covered,idx)[:,None]+np.arange(8)).ravel()
    w = all_weights[selected]
    # A single AMR leaf can contribute to multiple quadrature samples.
    _,group = np.unique(cells.reshape(-1,2),axis=0,return_inverse=True)
    by_leaf = all_weights@csr_matrix((np.ones(group.size),(np.arange(group.size),group)))
    neff = 1./np.asarray(by_leaf.power(2).sum(axis=1)).ravel()
    profiles["effective_leaves_by_covered_ring"] = neff.reshape(-1,8).tolist()
    neff = neff[selected]
    models = {}
    for key,v in blurred.items():
        samples = v[np.searchsorted(covered,idx),::step]
        models[key] = velocity_bend(r[idx],samples) if np.isfinite(samples).all() else None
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
