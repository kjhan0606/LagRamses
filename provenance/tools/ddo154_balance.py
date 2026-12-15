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


def joint_support(mass,pressure,gravity,vertical,rows,inclination=67.9):
    """Least dilation of the native squared-speed box across all weak windows."""
    from scipy.optimize import linprog

    vr,er,vd,ed = rows[:,[2,3,8,9]].T
    speed,error = np.r_[vr,vd],np.r_[er,ed]
    n = len(vr)
    if (not n or mass.ndim!=2 or not len(mass) or mass.shape!=pressure.shape
            or mass.shape[1]!=n or gravity.shape!=vertical.shape or gravity.shape!=(n,)
            or not all(np.isfinite(x).all() for x in (mass,pressure,speed,error,gravity,vertical))
            or min(vertical)<=0 or min(gravity)<=0 or min(error)<0 or min(speed-error)<=0
            or np.any(mass<0) or not 0<=inclination<=90):
        raise ValueError("Invalid joint support inputs")
    np.testing.assert_allclose(mass.sum(axis=1),1.,rtol=1.e-12,atol=0.)
    # Equal in-plane dispersions cancel the azimuthal stress difference.
    sin2 = np.sin(np.deg2rad(inclination))**2
    offset = np.r_[np.zeros(n),vertical*(1-sin2)]
    base = speed**2-offset
    lower,upper = error*(2*speed-error),error*(2*speed+error)
    rhs = mass@gravity
    out = {}
    for name,bound in (("isotropic",(1.,1.)),("constant_ratio",(0.,None)),("variable_ratio",(0.,None))):
        # The shared native radial variance is basis @ k for both window widths.
        basis = np.diag(vertical) if name=="variable_ratio" else vertical[:,None]
        count = basis.shape[1]
        projection = np.zeros((2*n,n+count))
        projection[:n,:n] = np.eye(n)
        projection[n:,n:] = basis*sin2
        inequalities = np.column_stack((np.vstack((projection,-projection)),-np.r_[upper,lower]))
        equality = np.column_stack((mass,pressure@basis,np.zeros(len(mass))))
        fit = linprog(np.r_[np.zeros(n+count),1.], A_ub=inequalities,b_ub=np.r_[base,-base],
                      A_eq=equality,b_eq=rhs,bounds=[(0.,None)]*n+[bound]*count+[(0.,None)],method="highs")
        if fit.status==2:
            out[name] = dict(status="infeasible_even_without_error_bounds")
            continue
        if not fit.success:
            raise ArithmeticError(fit.message)
        k,t = fit.x[n:-1],fit.x[-1]
        v2 = fit.x[:n]
        radial = basis@k
        projected = vertical*(1-sin2)+sin2*radial
        delta = np.r_[v2,projected]-speed**2
        residual = mass@v2 + pressure@radial - rhs
        # Independently eliminate radial pressure using the projected widths.
        eliminated = sin2*(mass@v2-rhs)+pressure@(projected-(1-sin2)*vertical)
        if (not np.isfinite(fit.x).all() or min(fit.x)<0 or max(abs(residual))>1.e-6
                or max(abs(eliminated))>1.e-6
                or np.any(delta>t*upper+1.e-6) or np.any(delta< -t*lower-1.e-6)):
            raise ArithmeticError("Joint support witness failed replay")
        out[name] = dict(status="inside" if t<1-1.e-7 else "outside" if t>1+1.e-7 else "boundary",
                         dilation_v2=float(t),radial_over_vertical_variance=k.tolist() if count>1 or name=="variable_ratio" else float(k[0]),
                         rotation_kms=np.sqrt(v2).tolist(),projected_dispersion_kms=np.sqrt(projected).tolist(),
                         max_window_residual_v2=float(max(abs(residual))))
    minima = [row.get("dilation_v2",np.inf) for row in out.values()]
    if any(b>a+1.e-7*max(1.,a) for a,b in zip(minima,minima[1:])):
        raise ArithmeticError("Relaxing the anisotropy constraint increased the minimum")
    return dict(inclination_deg=inclination,**out)


def evaluate(r,gas,table,models,weights=None):
    scale = 4040*np.pi/648000
    np.testing.assert_allclose(r,scale*np.arange(60,361,15),atol=1e-12,rtol=0)
    rows = table[3:24]
    np.testing.assert_allclose(rows[:,0]*scale,r,atol=1e-12,rtol=0)
    centers = r[4:17:2]
    observed = rows[:,2]**2
    operators = []
    results = []
    for width in (30,60):
        mass,pressure = kernels(r,gas,centers,width*scale)
        np.testing.assert_allclose(mass.sum(axis=1),1.,rtol=1.e-12)
        operators.append((mass,pressure))
        item = dict(half_width_arcsec=width,observed_v2=(mass@observed).tolist(),
                    published_drift_v2=(mass@rows[:,4]**2).tolist(),models={})
        for name,(force,required) in models.items():
            item["models"][name] = {
                key:balance(mass,pressure,force,d,observed)
                for key,d in (("iorio_dispersion",rows[:,8]**2),("vertical_equilibrium",required))}
        item["shape"] = shape_comparison(r,mass,rows[:,2],rows[:,3],item["models"],
                                         np.asarray(item["published_drift_v2"]))
        if weights is not None:
            item["bend_loss_bounds_v4"] = bend_bounds(item,mass,pressure,weights,rows)
        results.append(item)
    both_mass,both_pressure = (np.vstack(arrays) for arrays in zip(*operators))
    joint = {name:joint_support(both_mass,both_pressure,g,d,rows) for name,(g,d) in models.items()}
    return dict(joint_support=joint,radius_kpc=r.tolist(),observed_dispersion2=np.square(rows[:,8]).tolist(),
                profiles={name:dict(gravity_v2=g.tolist(),required_dispersion2=d.tolist())
                          for name,(g,d) in models.items()},windows=results)


def shared_bounds(q,n,rotation,dispersion,vr,er,vd,ed):
    """Exact NFW minus QUMOND squared loss range for a common native velocity box."""
    q,n,rotation,dispersion,vr,er,vd,ed = map(
        lambda x: np.asarray(x,float),(q,n,rotation,dispersion,vr,er,vd,ed))
    if (q.ndim!=1 or not len(q) or q.shape!=n.shape or vr.ndim!=1 or not len(vr)
            or not vr.shape==er.shape==vd.shape==ed.shape
            or rotation.shape!=dispersion.shape or rotation.shape!=(len(q),len(vr))
            or not all(np.isfinite(x).all() for x in (q,n,rotation,dispersion,vr,er,vd,ed))
            or np.any(er<0) or np.any(ed<0) or np.any(vr<er) or np.any(vd<ed)):
        raise ValueError("Invalid common velocity box")
    # q,n are nominal model minus observation. Both lose the same perturbation.
    gap = n-q
    base = float(gap@(n+q))
    terms = []
    for matrix,v,e in ((rotation,vr,er),(dispersion,vd,ed)):
        slope = -2*(gap@matrix)
        changes = slope*np.stack((e*(e-2*v),e*(e+2*v)))
        terms.append(np.array([changes.min(axis=0).sum(),changes.max(axis=0).sum()]))
    bounds = base+terms[0]+terms[1]
    if not np.isfinite(bounds).all():
        raise ValueError("Invalid loss interval")
    return dict(nominal=base,rotation_only=(base+terms[0]).tolist(),
                dispersion_only=(base+terms[1]).tolist(),joint=bounds.tolist(),
                ordering="qumond" if bounds[0]>0 else "nfw" if bounds[1]<0 else "undetermined")


def bend_bounds(item,mass,pressure,weights,rows):
    """Use the two fixed pilot stencils on squared speeds, with no logarithmic conversion."""
    weights = np.asarray(weights,float)
    if weights.shape!=(2,7) or not np.isfinite(weights).all() or np.linalg.matrix_rank(weights)!=2:
        raise ValueError("Invalid pilot contrasts")
    np.testing.assert_allclose(weights.sum(axis=1),0.,atol=1.e-12)
    vr,er,vd,ed = rows[:,[2,3,8,9]].T
    results = []
    for closure in ("iorio_dispersion","vertical_equilibrium"):
        def residual(name):
            return weights@item["models"][name][closure]["minus_observed_v2"]
        # Maximize the pressure correction separately for each window.
        penalty = np.zeros(len(mass))
        if closure=="iorio_dispersion":
            penalty = np.maximum(pressure*(ed*(ed-2*vd)),pressure*(ed*(ed+2*vd))).sum(axis=1)
        def minimum(name):
            return np.asarray(item["models"][name][closure]["streaming_v2"])-penalty
        q = residual("qumond")
        rotation = weights@mass
        dispersion = weights@pressure if closure=="iorio_dispersion" else np.zeros_like(rotation)
        for name in item["models"]:
            if name=="qumond":
                continue
            n = residual(name)
            entry = dict(anchor=name,closure=closure,qumond_residual_v2=q.tolist(),nfw_residual_v2=n.tolist())
            lowest = np.minimum(minimum("qumond"),minimum(name))
            entry["minimum_streaming_v2"] = lowest.tolist()
            if np.any(lowest<=0):
                entry["status"] = "nonpositive_in_box"
                results.append(entry)
                continue
            from ddo154_log_bends import log_bounds
            kernel = pressure if closure=="iorio_dispersion" else np.zeros_like(pressure)
            fields = [item["models"][key][closure]["streaming_v2"] for key in ("qumond",name)]
            entry["log_acceleration"] = {}
            entry["status"] = "compared"
            for label,s in (("first",slice(0,1)),("second",slice(1,2)),("both",slice(None))):
                entry["log_acceleration"][label] = log_bounds(*fields,mass,kernel,weights[s],rows)
                entry[label] = shared_bounds(q[s],n[s],rotation[s],dispersion[s],vr,er,vd,ed)
            results.append(entry)
    return results
