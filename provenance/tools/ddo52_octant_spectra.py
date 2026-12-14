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


def emitting_pixels(meta,matrix,sample):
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
    return weights[:,inside],flux,r[inside],phi[inside],inc


def spectra(meta,matrix,sample,velocity,widths,radii,fields,response):
    w,flux,r,phi,inc = emitting_pixels(meta,matrix,sample)
    _,drift = tracer(RINGS,8.,77.,1.2)
    for name,field in fields.items():
        speed = streams(radii,field,drift,response)
        los = project(speed,r,phi,inc,0.)
        lines = np.empty((w.shape[0],len(velocity)))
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
                           window_predictions_kms={k:values[k][1].tolist() for k in ("qumond",control)},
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


def observed_residuals(rows,estimates,shift):
    """Pilot residuals use observed minus model, with identical windows and directions."""
    t = np.log(2)/np.log(3)
    bend = np.array([t-1,1.,-t])
    by_window = {e[0]["halfwidth_kms"]:e for e in estimates}
    widths = sorted(by_window)
    if len(widths)!=2:
        raise ValueError("Expected two paired windows")
    predictions = {}
    for row in rows:
        for model,values in row["window_predictions_kms"].items():
            key = row["response"],model
            per_window = predictions.setdefault(key,{})
            h = row["halfwidth_kms"]
            if h in per_window:
                np.testing.assert_array_equal(per_window[h],values)
            per_window[h] = np.asarray(values)
    output = []
    for (response,model),pred in predictions.items():
        comparisons = []
        for h in widths:
            noise,observed,_ = by_window[h]
            residual = observed-pred[h]
            item = dict(halfwidth_kms=h,status=noise["status"],
                        observed_kms=[float(x) if np.isfinite(x) else None for x in observed],
                        residual_kms=[float(x) if np.isfinite(x) else None for x in residual])
            if noise["status"]=="ok":
                cov = np.asarray(noise["ring_covariance_kms2"])
                item["bend_residual_kms"] = float(bend@residual)
                eig = np.linalg.eigvalsh(cov)
                if eig[0]>1e-10*eig[-1]:
                    item["noise_only_residual_norm"] = float(np.linalg.norm(
                        np.linalg.solve(np.linalg.cholesky(cov),residual)))
                else:
                    item["status"] = "singular_covariance"
            comparisons.append(item)
        expected = pred[widths[1]]-pred[widths[0]]
        change = [float(r["shift_kms"]-x) if "shift_kms" in r else None
                  for r,x in zip(shift["rings"],expected,strict=True)]
        entry = dict(response=response,model=model,windows=comparisons,
                     residual_change_kms=change)
        if shift["status"]=="ok":
            entry["bend_residual_change_kms"] = float(bend@change)
            np.testing.assert_allclose(entry["bend_residual_change_kms"],
                comparisons[1]["bend_residual_kms"]-comparisons[0]["bend_residual_kms"],atol=1e-10)
        output.append(entry)
    return dict(wide_minus_narrow=shift,models=output)
