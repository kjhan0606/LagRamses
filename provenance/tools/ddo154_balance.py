"""Weak radial pressure balance for the fixed exponential gas sources."""
import numpy as np


def kernels(r,gas,centers,width):
    """Mass and pressure weights for tabulated moments linear between radii."""
    if (not np.isfinite(r).all() or not np.isfinite(gas).all() or not np.isfinite(centers).all()
            or not np.isfinite(width) or width<=0 or min(r)<=0 or np.any(np.diff(r)<=0)
            or np.any(np.diff(gas[:,0])<=0) or min(gas[:,1])<0 or gas[0,0]>r[0] or gas[-1,0]<r[-1]):
        raise ValueError("Invalid radial support")
    nodes,weights = np.polynomial.legendre.leggauss(5)
    mass,pressure = [],[]
    for center in centers:
        lo,hi = center-width,center+width
        if lo<r[0]-1.e-12 or hi>r[-1]+1.e-12:
            raise ValueError("Window outside tabulated domain")
        knots = np.union1d(r,gas[:,0])
        edges = np.r_[lo,knots[(knots>lo)&(knots<hi)],hi]
        half = np.diff(edges)[:,None]/2
        radius = (edges[:-1,None]+half*(nodes+1)).ravel()
        measure = (half*weights).ravel()*radius*np.interp(radius,*gas.T)
        x = (radius-center)/width
        f = (1-x*x)**2
        df = -4*x*(1-x*x)/width
        norm = measure@f
        if norm<=0:
            raise ValueError("Empty mass window")
        interp = np.column_stack([np.interp(radius,r,row) for row in np.eye(len(r))])
        mass.append((measure*f)@interp/norm)
        pressure.append((measure*(2*f+radius*df))@interp/norm)
    return np.array(mass),np.array(pressure)


def balance(mass,pressure,gravity,dispersion2,rotation2):
    if not np.isfinite([gravity,dispersion2,rotation2]).all() or min(map(np.min,(gravity,dispersion2,rotation2)))<=0:
        raise ValueError("Invalid squared speed")
    force = mass@gravity
    support = pressure@dispersion2
    streaming = force-support
    return dict(gravity_v2=force.tolist(),pressure_v2=support.tolist(),
                streaming_v2=streaming.tolist(),minus_observed_v2=(streaming-mass@rotation2).tolist(),
                nonpositive_indices=np.flatnonzero(streaming<=0).tolist())


def shape_comparison(r,mass,rotation,error,models,published):
    """Compare streaming shapes at fixed propagated rotation errors."""
    from ddo154_column import distances

    if not np.isfinite([rotation,error]).all() or min(rotation)<=0 or min(error)<=0:
        raise ValueError("Invalid rotation measurement")
    observed = mass@rotation**2
    jac = mass*(2*rotation*error)/(observed[:,None]*np.log(10))
    cov = {}
    for label,corr in (("independent",np.eye(len(r))),
                       ("exp_1kpc",np.exp(-np.abs(r[:,None]-r)))):
        matrix = jac@corr@jac.T
        np.linalg.cholesky(matrix)
        cov[label] = matrix.tolist()
    obs = dict(speed_kms=np.sqrt(observed),cov_dex2=cov)
    scores = {}
    for name,closures in models.items():
        gravity = np.asarray(closures["iorio_dispersion"]["gravity_v2"])
        variants = dict(no_pressure=gravity,published_drift=gravity-published)
        variants.update({key:np.asarray(row["streaming_v2"]) for key,row in closures.items()})
        scores[name] = {}
        for key,v2 in variants.items():
            if not np.isfinite(v2).all():
                raise ValueError("Invalid streaming estimate")
            scores[name][key] = distances(np.sqrt(v2),obs) if np.all(v2>0) else None
    gaps = {}
    for name,variants in scores.items():
        if name=="qumond":
            continue
        gaps[name] = {}
        for key,n in variants.items():
            q = scores["qumond"][key]
            gaps[name][key] = (None if q is None or n is None else
                               {label:n[label]**2-q[label]**2 for label in cov})
    return dict(rotation_cov_dex2=cov,shape_distance=scores,nfw_minus_qumond_distance2=gaps)


def evaluate(r,gas,table,models):
    scale = 4040*np.pi/648000
    np.testing.assert_allclose(r,scale*np.arange(60,361,15),atol=1e-12,rtol=0)
    rows = table[3:24]
    np.testing.assert_allclose(rows[:,0]*scale,r,atol=1e-12,rtol=0)
    centers = r[4:17:2]
    observed = rows[:,2]**2
    results = []
    for width in (30,60):
        mass,pressure = kernels(r,gas,centers,width*scale)
        np.testing.assert_allclose(mass.sum(axis=1),1.,rtol=1.e-12)
        item = dict(half_width_arcsec=width,observed_v2=(mass@observed).tolist(),
                    published_drift_v2=(mass@rows[:,4]**2).tolist(),models={})
        for name,(force,required) in models.items():
            item["models"][name] = {
                key:balance(mass,pressure,force,d,observed)
                for key,d in (("iorio_dispersion",rows[:,8]**2),("vertical_equilibrium",required))}
        item["shape"] = shape_comparison(r,mass,rows[:,2],rows[:,3],item["models"],
                                         np.asarray(item["published_drift_v2"]))
        results.append(item)
    return dict(radius_kpc=r.tolist(),observed_dispersion2=np.square(rows[:,8]).tolist(),
                profiles={name:dict(gravity_v2=g.tolist(),required_dispersion2=d.tolist())
                          for name,(g,d) in models.items()},windows=results)
