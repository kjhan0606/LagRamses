"""Fixed-field pilot spectra sampled at exactly the natural-cube sky positions."""
import numpy as np
from scipy.sparse import coo_matrix

from ddo52_field_pair import RINGS, load_fields, project, streams, tracer
from ddo52_hi_calibration import spatial_kernel
from ddo52_hi_refit import PUBLISHED_ANGLES


def stencil(sample, kernel, shape):
    """Apply the bilinear interpolation after beam convolution, before spectral moments."""
    y,x,w = sample
    if kernel.ndim!=2 or not all(size%2 for size in kernel.shape):
        raise ValueError("Kernel must have a central pixel")
    dy,dx = np.indices(kernel.shape)
    sy = y[:,:,None]+kernel.shape[0]//2-dy.ravel()
    sx = x[:,:,None]+kernel.shape[1]//2-dx.ravel()
    if np.any((sy<0)|(sx<0)|(sy>=shape[0])|(sx>=shape[1])):
        raise ValueError("Beam crosses crop boundary")
    points,index = np.unique((sy*shape[1]+sx).ravel(),return_inverse=True)
    values = w[:,:,None]*kernel.ravel()
    rows = np.broadcast_to(np.arange(len(y))[:,None,None],values.shape)
    matrix = coo_matrix((values.ravel(),(rows.ravel(),index)),shape=(len(y),len(points))).tocsr()
    np.testing.assert_allclose(matrix.sum(axis=1),1.,atol=1e-12)
    return matrix,np.unravel_index(points,shape)


def spectra(meta,matrix,sample,velocity,widths,radii,fields,response):
    inc,pa = np.deg2rad(PUBLISHED_ANGLES)
    beam = meta["beam_arcsec"]
    kernel = spatial_kernel(matrix,beam,np.deg2rad(meta["beam_pa_deg"]),inc,pa,2.00257)
    weights,(y,x) = stencil(sample,kernel,meta["shape"][1:])
    cx,cy = meta["centre_zero_based"]
    east,north = matrix@np.array([x-cx,y-cy])
    major = east*np.sin(pa)+north*np.cos(pa)
    minor = (east*np.cos(pa)-north*np.sin(pa))/np.cos(inc)
    r,phi = np.hypot(major,minor),np.arctan2(minor,major)
    inside = r<=RINGS[-1]
    density,_ = tracer(r[inside],8.,77.,1.2)
    flux = density*np.prod(beam)/(8794*np.cos(inc))
    _,drift = tracer(RINGS,8.,77.,1.2)
    w = weights[:,inside]
    for name,field in fields.items():
        speed = streams(radii,field,drift,response)
        los = project(speed,r[inside],phi[inside],inc,0.)
        lines = np.empty((weights.shape[0],len(velocity)))
        for i,(v,dv) in enumerate(zip(velocity,widths,strict=True)):
            sigma = np.hypot(8.,.424*dv)
            lines[:,i] = w@(flux*np.exp(-.5*((v-los)/sigma)**2)/(np.sqrt(2*np.pi)*sigma))
        if not np.all(np.isfinite(lines)) or np.any(w@flux<=0):
            raise ValueError("Missing model spectra")
        yield name,lines


def amplitudes(lines,velocity,widths,centres,halfwidth):
    window = abs(velocity[None,:]-centres[:,None])<=halfwidth
    mass = lines*widths
    total = mass.sum(axis=1)
    kept = (mass*window).sum(axis=1)
    if np.any(kept<=0) or not np.isfinite(kept).all():
        raise ValueError("No model flux in window")
    def measure(m):
        v = m@velocity/m.sum(axis=1)
        return v.reshape(3,8)@((-1.)**np.arange(8)/8)
    return measure(mass),measure(mass*window),float(np.min(kept/total))


def compare(meta,matrix,sample,velocity,widths,centres,noise):
    radii,fields = load_fields("natural")
    t = np.log(2)/np.log(3)
    bend = np.array([t-1,1.,-t])
    rows = []
    for response in (0.,1.):
        models = dict(spectra(meta,matrix,sample,velocity,widths,radii,fields,response))
        for errors in noise:
            h = errors["halfwidth_kms"]
            values = {k:amplitudes(v,velocity,widths,centres,h) for k,v in models.items()}
            for control in ("nfw_plus_baryons","local_vector"):
                full,cut = [values["qumond"][i]-values[control][i] for i in (0,1)]
                row = dict(response=response,halfwidth_kms=h,control=control,
                           minimum_retained_flux={k:v[2] for k,v in values.items()},
                           full_gap_kms=full.tolist(),window_gap_kms=cut.tolist(),
                           full_bend_gap_kms=float(bend@full),window_bend_gap_kms=float(bend@cut),
                           support=errors["status"])
                if errors["status"]=="ok":
                    cov = np.asarray(errors["ring_covariance_kms2"])
                    if np.linalg.eigvalsh(cov)[0]>1e-10*np.linalg.eigvalsh(cov)[-1]:
                        row["noise_only_ring_distance"] = float(np.linalg.norm(
                            np.linalg.solve(np.linalg.cholesky(cov),cut)))
                        row["noise_only_signed_bend_ratio"] = float(bend@cut/np.sqrt(bend@cov@bend))
                    else:
                        row["support"] = "singular_covariance"
                rows.append(row)
    return rows
