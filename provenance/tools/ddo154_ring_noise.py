"""Paired channel noise in a fixed-window, flux-weighted DDO 154 harmonic fit."""
import numpy as np
from astropy.io import fits

from ddo154_hi_annuli import MAPS, read_map


def fit(cube, v, dv, rings, axis):
    """Signed flux normal equations. No division by noisy single-pixel flux."""
    x = np.column_stack([np.ones(len(axis)),axis[:,None]*(rings[:,None]==np.arange(7))])
    if (cube.shape!=(len(v),len(axis)) or dv.shape!=v.shape or min(dv)<=0 or
            not all(np.isfinite(a).all() for a in (cube,v,dv,x)) or
            not np.isin(rings,np.arange(7)).all()):
        raise ValueError("Invalid channel weights")
    flux = dv@cube
    moment = (v*dv)@cube
    normal = (x.T*flux)@x
    ev = np.linalg.eigvalsh(normal)
    if ev[0]<=1.e-10*ev[-1]:
        raise ValueError("Insufficient net flux or angular coverage")
    operator = np.linalg.solve(normal,x.T)
    coeff = operator@moment
    if not (np.all(coeff[1:]>0) or np.all(coeff[1:]<0)):
        raise ValueError("Inconsistent rotation sense")
    sign = np.sign(coeff[1])
    # d beta = (X' F X)^-1 X' (dM - dF X beta)
    return coeff,sign*operator[1:],x@coeff


def project(noise, solution, v, dv):
    """Rows index noise planes. Columns index target channels and rings."""
    _,op,mean = solution
    if noise.ndim!=2 or noise.shape[1]!=len(mean) or not np.isfinite(noise).all():
        raise ValueError("Invalid sideband")
    a = noise@op.T
    b = noise@(op*mean).T
    return dv[None,:,None]*(v[None,:,None]*a[:,None,:]-b[:,None,:])


def covariance(response, block):
    """Biased stationary lag estimate with Bartlett taper, via a Gram matrix."""
    n,m,k = response.shape
    if not 1<=block<=n or not np.isfinite(response).all():
        raise ValueError("Invalid block length or noise")
    # Each block origin and each relative channel shift contributes one vector.
    # Zero padding prevents high and low channels from touching across a seam.
    gram = np.zeros((k,k))
    for start in range(1-block,n):
        shifted = np.zeros((m+block-1,k))
        for j in range(block):
            if 0<=start+j<n:
                shifted[block-1-j:block-1-j+m] += response[start+j]
        gram += shifted.T@shifted
    return gram/(n*block)


def summarize(response, block):
    cov = covariance(response,block)
    rms = np.sqrt(np.diag(cov))
    if not np.all(rms>0):
        raise ValueError("Unresolved ring noise")
    corr = cov/np.outer(rms,rms)
    return dict(block_channels=block,covariance_kms2=cov.tolist(),rms_kms=rms.tolist(),
                adjacent=[np.diag(corr[i:i+7,i:i+7],1).tolist() for i in (0,7)],
                same_ring_cross=np.diag(corr[:7,7:]).tolist())


def footprint(folder):
    common = None
    for name in MAPS:
        data,(east,north),_,_ = read_map(folder/name)
        if common is None:
            pa,inc = np.radians([226.1,67.9])
            x = east*np.sin(pa)+north*np.cos(pa)
            y = east*np.cos(pa)-north*np.sin(pa)
            r = np.hypot(x,y/np.cos(inc))
            common = (r>=105)&(r<315)
        common &= data!=0
    return common,((r[common]-105)//30).astype(int),np.sin(inc)*x[common]/r[common]


def run(folder,metadata,*,matched=False):
    mask,rings,axis = footprint(folder)
    grid = np.array(metadata["velocity_kms"])
    widths = -np.diff(metadata["edges_kms"])
    sides = {key:np.asarray(info["channel_fits"])-1 for key,info in metadata["sidebands"].items()}
    planes = []
    for f in metadata["files"]:
        with fits.open(folder/f["file"],memmap=True) as hdul:
            planes.append(np.stack([plane[mask] for plane in hdul[0].data[0]]).astype(float))
            if matched and len(planes)==2:
                from astropy.wcs import WCS
                from ddo154_beam_match import matching_kernel, extract
                matrix = WCS(hdul[0].header).celestial.pixel_scale_matrix
                kernel, details = matching_kernel(f["beam_deg"], metadata["files"][0]["beam_deg"], matrix)
                smoothed = extract(hdul[0].data[0], mask, kernel)
    def pair(a,b):
        return compare([a,b],rings,axis,grid,widths,sides)
    native = pair(*planes)
    if matched:
        return native, dict(beam=details, common=pair(planes[0],smoothed),
                            smoothing=compare([planes[1],smoothed],rings,axis,grid,widths,sides,
                                              order=("robust","robust_smoothed")))
    return native


def compare(planes,rings,axis,grid,widths,sides,order=("natural","robust")):
    out = []
    for half_width in (65.,80.):
        ids = np.flatnonzero(abs(grid-375.)<=half_width)
        v,dv = grid[ids]-375.,widths[ids]
        if any(np.intersect1d(ids,s).size for s in sides.values()):
            raise ValueError("Overlapping windows")
        fits_by_map = [fit(p[ids],v,dv,rings,axis) for p in planes]
        if fits_by_map[0][0][1]*fits_by_map[1][0][1]<=0:
            raise ValueError("Opposite senses in paired cubes")
        results = {}
        for key,s in sides.items():
            response = np.concatenate([project(p[s],sol,v,dv)
                                       for p,sol in zip(planes,fits_by_map)],axis=2)
            results[key] = [summarize(response,b) for b in (1,3,5)]
        out.append(dict(half_width_kms=half_width,channel_fits=(ids+1).tolist(),
                        systemic_kms=[float(sol[0][0]+375.) for sol in fits_by_map],
                        rotation_kms=[abs(sol[0][1:]).tolist() for sol in fits_by_map],
                        sidebands=results))
    return dict(order=list(order),radii_arcsec=list(range(120,301,30)),
                pixels=np.bincount(rings).tolist(),windows=out,
                scope="Fixed footprint and geometry. Linearized additive channel noise only.")
