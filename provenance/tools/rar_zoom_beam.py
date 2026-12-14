"""Common thin-disc beam diagnostic for native gas and fixed-source gravity."""
import numpy as np
from scipy.sparse import csr_matrix

from ngc1744_beam_null import beam_weights
from rar_zoom_octants import velocity_bend
from ramses_snapshot_units import M_PER_KPC


def measure(r, phi, view, density, los, cells, fields):
    """Use the same physical sky covariance and midplane density for every model."""
    r,phi = np.asarray(r),np.asarray(phi)
    idx = view["indices"]
    inc = np.deg2rad(view["inclination_deg"])
    cov = np.asarray(view["beam_cov_kpc2"],float)
    if (cov.shape!=(2,2) or not np.isfinite(cov).all() or not np.array_equal(cov,cov.T)
            or np.linalg.eigvalsh(cov)[0]<=0 or not 0<inc<np.pi/2):
        raise ValueError("Invalid sky beam or inclination")
    shape = (len(r),len(phi))
    if (len(phi)%8 or not np.allclose(phi,np.arange(len(phi))*2*np.pi/len(phi))
            or r[0]<=0 or not np.all(np.diff(r)>0) or density.shape!=shape
            or not np.all(np.isfinite(density)&(density>0)) or los.shape!=shape
            or not np.isfinite(los).all() or cells.shape!=shape+(2,)):
        raise ValueError("Invalid disc samples")
    # Bound the deprojected footprint by its longest principal radius.
    deproj = np.diag([1.,1./np.cos(inc)])
    reach = 5*np.sqrt(np.linalg.eigvalsh(deproj@cov@deproj)[-1])
    if r[idx[0]]-reach<=r[0] or r[idx[-1]]+reach>=r[-1]:
        raise ValueError("Extend radial sampling to contain the five-sigma beam")
    xy = r[:,None,None]*np.stack([np.cos(phi),np.sin(phi)*np.cos(inc)],axis=1)
    targets = xy[idx,::len(phi)//8]
    # Trapezoid quadrature in polar area. Projection contributes a common factor.
    flux = density*(r*np.gradient(r))[:,None]
    flux[[0,-1]] *= .5
    w,valid = beam_weights(xy.reshape(-1,2),flux.ravel(),targets,cov,cutoff=5.)
    if not valid.all():
        raise ValueError("Missing beam apertures")
    # A single AMR leaf can contribute to multiple quadrature samples.
    _,group = np.unique(cells.reshape(-1,2),axis=0,return_inverse=True)
    by_leaf = w@csr_matrix((np.ones(group.size),(np.arange(group.size),group)))
    neff = 1./np.asarray(by_leaf.power(2).sum(axis=1)).ravel()
    used = np.unique(w.indices)
    def project(v):
        return velocity_bend(r[idx],(w@v.ravel()).reshape(3,8))
    models = {"gas":project(los)}
    for key,field in fields.items():
        g = np.asarray(field)
        if g.shape!=shape or not np.isfinite(g).all():
            raise ValueError("Invalid acceleration array")
        if np.any(g.ravel()[used]<=0):
            models[key] = None
            continue
        v = np.sqrt(np.maximum(g,0.)*r[:,None]*M_PER_KPC)/1000
        models[key] = project(v*np.cos(phi)*np.sin(inc))
    def gap(a,b):
        if models[a] is not None and models[b] is not None:
            return models[a]["bend_kms"]-models[b]["bend_kms"]
    sigma_min = np.sqrt(np.linalg.eigvalsh(cov)[0])
    return dict(max_radial_step_over_sigma=float(np.diff(r).max()/sigma_min),
                max_arc_step_over_sigma=float(2*np.pi*r[-1]/len(phi)/sigma_min),
                weight="midplane_density_times_area",cutoff_sigma=5.,
                effective_leaves=neff.reshape(3,8).tolist(),models=models,
                q_minus_full_kms=gap("qumond","halo"),qumond_minus_gas_kms=gap("qumond","gas"),
                full_minus_native_kms=gap("halo","native"),gas_minus_native_kms=gap("gas","native"))
