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


def support_gap(mass,pressure,q,halo,rows,inclination=67.9):
    """Closest physical profiles in units of the native squared-speed interval widths."""
    from scipy.optimize import linprog

    n = len(rows)
    vr,er,vd,ed = rows[:,[2,3,8,9]].T
    width = 4*np.r_[vr*er,vd*ed]
    if not np.isfinite(width).all() or np.any(width<0) or not 0<inclination<=90:
        raise ValueError("Invalid support gap scale")
    if min(width)==0:
        return dict(status="missing_positive_error_scale")
    s = np.sin(np.deg2rad(inclination))**2
    # Unknowns per galaxy model are rotation squared and in-plane variance.
    # A single vector covers both window widths. Width offsets differ by model.
    op = np.column_stack((mass,pressure))
    target = np.stack([mass@g for g,d in (q,halo)])
    floor = np.stack([np.r_[np.zeros(n),(1-s)*d] for g,d in (q,halo)])
    scale = np.r_[np.ones(n),np.full(n,s)]
    zeros = np.zeros_like(op)
    equality = np.column_stack((np.block([[op,zeros],[zeros,op]]),np.zeros(2*len(mass))))
    output = {}
    for name,size in (("rotation",n),("joint",2*n)):
        block = np.diag(scale)[:size]
        diff = np.column_stack((block,-block))
        offset = (floor[0]-floor[1])[:size]
        constraints = np.column_stack((np.vstack((diff,-diff)),-np.tile(width[:size],2)))
        fit = linprog(np.r_[np.zeros(4*n),1.],A_ub=constraints,b_ub=np.r_[-offset,offset],
                      A_eq=equality,b_eq=target.ravel(),bounds=(0,None),method="highs")
        if not fit.success:
            raise ArithmeticError(fit.message)
        profiles = fit.x[:-1].reshape(2,2*n)
        predicted = profiles*scale+floor
        upper = float(np.max(abs(predicted[0,:size]-predicted[1,:size])/width[:size]))
        if (not np.isfinite(fit.x).all() or np.min(profiles)<-1.e-8 or abs(fit.fun-upper)>1.e-7
                or np.max(abs(profiles@op.T-target))>1.e-6):
            raise ArithmeticError("Invalid profile witness")
        row = dict(upper=upper,rotation_squared=profiles[:,:n].tolist(),
                   radial_variance=profiles[:,n:].tolist(),projected_variance=predicted[:,n:].tolist())
        if size==2*n:
            # Independent lower bound from the pressure-eliminated equation.
            # Normalize the actual coefficients after combining overlapping windows.
            operator = np.column_stack((s*mass,pressure))
            radial = s*(target[0]-target[1])
            vertical = (1-s)*(pressure@(q[1]-halo[1]))
            rhs = radial+vertical
            m = len(mass)
            identity = np.eye(2*n)
            limits = np.block([[operator.T,-identity],[-operator.T,-identity]])
            if upper<=1.e-7:
                # The feasible pair is already within the LP replay tolerance.
                weights = np.zeros(m)
            else:
                dual = linprog(np.r_[-rhs,np.zeros(2*n)],
                               A_ub=np.vstack((limits,np.r_[np.zeros(m),width])),
                               b_ub=np.r_[np.zeros(4*n),1.],
                               bounds=[(None,None)]*m+[(0,None)]*(2*n),method="highs")
                if not dual.success:
                    raise ArithmeticError(dual.message)
                weights = dual.x[:m]
            coeff = weights@operator
            norm = abs(coeff)@width
            if norm>1.e-10:
                weights = weights/norm
                coeff = weights@operator
            else:
                weights = np.zeros_like(weights)
                coeff = np.zeros_like(coeff)
            lower = float(weights@rhs)
            scores = predicted@coeff
            if (not np.isfinite([lower,*scores]).all() or abs(coeff)@width>1+1.e-7
                    or lower< -1.e-7 or lower>upper+1.e-7 or abs(scores[0]-scores[1]-lower)>1.e-6):
                raise ArithmeticError("Inconsistent pressure projection")
            row.update(lower=max(0.,lower),window_weights=weights.tolist(),
                       radial_by_window=(weights*radial).tolist(),vertical_by_window=(weights*vertical).tolist(),
                       radial_gap_v2=radial.tolist(),vertical_gap_v2=vertical.tolist(),
                       rotation_weights=coeff[:n].tolist(),width_weights=coeff[n:].tolist(),
                       scores=scores.tolist())
        output[name] = row
    if output["rotation"]["upper"]>output["joint"]["upper"]+1.e-7:
        raise ArithmeticError("Adding widths reduced the minimum gap")
    return output


def spherical_support(mass,pressure,q,baryons,edges,basis,rows,inclination=67.9):
    """One stress-independent score against all declining spherical densities on the nodes."""
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix, hstack

    vr,er,vd,ed = rows[:,[2,3,8,9]].T
    widths = 4*np.r_[vr*er,vd*ed]
    if (not 0<inclination<=90 or not np.isfinite(widths).all() or np.any(widths<=0)
            or basis.shape!=(len(widths),len(edges)) or not len(edges)
            or not np.isfinite(basis).all() or np.any(basis<0)):
        raise ValueError("Invalid spherical comparison")
    s = np.sin(np.deg2rad(inclination))**2
    gravity = np.column_stack((s*mass,(1-s)*pressure))
    observable = np.column_stack((s*mass,pressure))
    source = np.concatenate(q)-np.concatenate(baryons)
    target = gravity@source
    columns = gravity@basis
    norm = np.max(abs(columns),axis=0)
    keep = norm>0
    matrix = columns[:,keep]/norm[keep]
    # A c + L diag(widths) z = target, c >= 0. Minimize max |z|.
    n,m = len(widths),matrix.shape[1]
    identity = np.eye(n)
    inequalities = hstack((csr_matrix((2*n,m)),np.vstack((identity,-identity)),-np.ones((2*n,1))))
    system = np.column_stack((matrix,observable*widths,np.zeros(len(target))))
    fit = linprog(np.r_[np.zeros(m+n),1.],A_ub=inequalities,b_ub=np.zeros(2*n),
                  A_eq=system,b_eq=target,bounds=[(0,None)]*m+[(None,None)]*n+[(0,None)],method="highs",
                  options={"primal_feasibility_tolerance":1.e-9,"dual_feasibility_tolerance":1.e-9})
    if not fit.success:
        raise ArithmeticError(fit.message)
    coeff = np.zeros(len(edges))
    coeff[keep] = np.maximum(fit.x[:m],0.)/norm[keep]
    used = coeff>0
    extra = basis[:,used]@coeff[used]
    shifts = fit.x[m:-1]*widths
    np.testing.assert_allclose(observable@shifts+gravity@extra,target,rtol=1.e-9,atol=1.e-6)
    halo = np.split(np.concatenate(baryons)+extra,2)
    witness = support_gap(mass,pressure,q,halo,rows,inclination)
    upper = witness["joint"]["upper"]
    # Equality marginals give window weights. An unbounded halo mass
    # makes even a tiny positive coefficient unsafe. Repair all signs
    # using a row strictly positive on every normalized ball if available.
    h = fit.eqlin.marginals.copy()
    repair = "none"
    if fit.fun<=1.e-7:
        h.fill(0.)
        repair = "within_tolerance"
    elif m and np.max(h@matrix)>=-1.e-12*max(1.,abs(h).sum()):
        floor = matrix.min(axis=1)
        j = int(np.argmax(floor))
        if floor[j]>0:
            h[j] -= (max(0.,np.max(h@matrix))+1.e-12*max(1.,abs(h).sum()))/floor[j]
            repair = "shift"
        else:
            h.fill(0.)
            repair = "no_positive_row"
    h /= max(1.,float(abs(h@observable)@widths))
    if h@target<=0:
        h.fill(0.)
    weights = h@observable
    lower = float(h@target)
    if (not np.isfinite([lower,upper,fit.fun]).all() or np.any(h@columns>0)
            or abs(weights)@widths>1+1.e-10 or lower>fit.fun+1.e-6 or fit.fun>upper+1.e-6):
        raise ArithmeticError("Spherical observable bounds disagree")
    baseline = float(h@(gravity@np.concatenate(baryons)))
    speed,err = np.r_[vr,vd],np.r_[er,ed]
    if np.any(err>=speed) or np.any(err<=0):
        raise ValueError("Expected strictly positive speed intervals")
    ends = weights*np.square([speed-err,speed+err])
    lo,hi = ends.min(axis=0).sum(),ends.max(axis=0).sum()
    np.testing.assert_allclose(hi-lo,abs(weights)@widths,atol=1.e-9,rtol=1.e-9)
    observation = dict(score=float(weights@speed**2),interval=[float(lo),float(hi)],
                       lower_minus_halo_ceiling=float(lo-baseline),
                       qumond_minus_upper=float(baseline+lower-hi))
    return dict(lower=lower,relaxed_minimum=float(fit.fun),upper=upper,repair=repair,
                window_weights=h.tolist(),rotation_weights=weights[:n//2].tolist(),
                width_weights=weights[n//2:].tolist(),halo_score_ceiling=baseline,
                qumond_score=baseline+lower,observation=observation,ball_radii_kpc=edges[used].tolist(),
                ball_force_per_radius_v2_kpc2=coeff[used].tolist(),witness=witness)


def evaluate(r,gas,table,models,weights=None,*,sphere=None):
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
    gaps = {key:support_gap(both_mass,both_pressure,models["qumond"],model,rows)
            for key,model in models.items() if key!="qumond"}
    extra = {}
    if sphere is not None:
        baryons,edges,basis = sphere
        extra["spherical_support"] = spherical_support(both_mass,both_pressure,models["qumond"],
                                                       baryons,edges,basis,rows)
    return dict(**extra,joint_support=joint,support_gaps=gaps,radius_kpc=r.tolist(),observed_dispersion2=np.square(rows[:,8]).tolist(),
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


SCORE_TOL = 1.e-7


def interval_decision(scores, interval):
    """Test only the verified score, never interpolate discrete force settings."""
    q,b = (np.asarray(scores[key],dtype=float) for key in ("qumond","baryons"))
    limits = np.asarray(interval,dtype=float)
    if (q.ndim!=1 or not q.size or b.shape!=q.shape or limits.shape!=(2,)
            or not np.isfinite(np.r_[q,b,limits]).all() or limits[0]>limits[1]):
        raise ValueError("Invalid projected predictions or interval")
    low,high = limits
    ceiling = b.max()
    distance = np.maximum(0.,np.maximum(low-q,q-high))
    overlap = np.flatnonzero(distance<=SCORE_TOL).tolist()
    above = bool(low-ceiling>SCORE_TOL)
    if q.min()-ceiling<=SCORE_TOL:
        status = "no_common_threshold"
    elif above:
        status = "above_halo_ceiling_with_qumond_overlap" if overlap else "outside_both"
    else:
        status = "inconclusive" if overlap else "no_qumond_overlap"
    return dict(status=status,qumond_indices=overlap,nearest_qumond_distance=float(distance.min()),
                lower_minus_halo_ceiling=float(low-ceiling),tolerance=SCORE_TOL)


def precision_ranges(scores, coeff, speed, error):
    """Shrink native errors at fixed centres and fixed score, without refitting."""
    c,v,e = (np.asarray(x,dtype=float) for x in (coeff,speed,error))
    if (v.ndim!=1 or not v.size or c.shape!=v.shape or e.shape!=v.shape
            or not np.isfinite(np.r_[c,v,e]).all() or np.any(e<=0) or np.any(v<=e)):
        raise ValueError("Invalid precision inputs")
    steps = 1000000

    def first_true(predicate):
        # The interval expands monotonically as native errors grow.
        lo,hi = -1,steps+1
        while hi-lo>1:
            mid = (lo+hi)//2
            if predicate(mid):
                hi = mid
            else:
                lo = mid
        return hi

    def scenario(mask):
        def decision(k):
            delta = e*np.where(mask,k/steps,1.)
            ends = c*np.square([v-delta,v+delta])
            return interval_decision(scores,[ends.min(axis=0).sum(),ends.max(axis=0).sum()])

        initial = decision(steps)
        if initial["status"]=="no_common_threshold":
            return dict(status="no_common_threshold",inclusive_range=None)
        if not initial["qumond_indices"]:
            return dict(status="no_qumond_at_full_errors",inclusive_range=None)
        first = first_true(lambda k: bool(decision(k)["qumond_indices"]))
        last = first_true(lambda k: decision(k)["lower_minus_halo_ceiling"]<=SCORE_TOL)-1
        if first>last:
            return dict(status="no_joint_range_on_grid",inclusive_range=None)
        left,right = decision(first),decision(last)
        if any(d["status"]!="above_halo_ceiling_with_qumond_overlap" for d in (left,right)):
            raise ArithmeticError("Inconsistent precision endpoints")
        return dict(status="overlap_above_ceiling",inclusive_range=[first/steps,last/steps],
                    first_indices=left["qumond_indices"],last_indices=right["qumond_indices"])

    if v.size%2:
        raise ValueError("Expected paired rotation and dispersion profiles")
    rot = np.arange(v.size)<v.size//2
    return dict(steps=steps,both=scenario(np.ones_like(rot)),
                rotation_only=scenario(rot),dispersion_only=scenario(~rot))


def common_projection(mass,pressure,rows,settings,inclination=67.9):
    """One observable and threshold across grids, heights and all declining spheres."""
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix, hstack

    s = np.sin(np.deg2rad(inclination))**2
    gravity = np.column_stack((s*mass,(1-s)*pressure))
    observable = np.column_stack((s*mass,pressure))
    vr,er,vd,ed = rows[:,[2,3,8,9]].T
    v,e = np.r_[vr,vd],np.r_[er,ed]
    widths = 4*v*e
    if (not settings or not 0<inclination<=90 or not np.isfinite([v,e]).all()
            or min(e)<=0 or min(v-e)<=0):
        raise ValueError("Invalid common score domain")
    labels,q,b,balls,individual = zip(*settings,strict=True)
    if len(set(labels))!=len(labels):
        raise ValueError("Duplicate pressure setting")
    q,b = gravity@np.stack(q).T,gravity@np.stack(b).T
    columns = gravity@np.column_stack(balls)
    if not all(np.isfinite(x).all() for x in (q,b,columns)):
        raise ValueError("Nonfinite pressure setting")
    scale = abs(columns).max(axis=0)
    a = columns[:,scale>0]/scale[scale>0]
    m,n,k = a.shape[1],len(widths),len(labels)
    # Distance between the convex hulls in projected coordinates.
    # Each model has its own simplex of settings. All ball rays are unbounded.
    eq = np.column_stack((a,-q,b,observable*widths,np.zeros(len(mass))))
    simplex = np.zeros((2,eq.shape[1]))
    simplex[0,m:m+k] = 1.
    simplex[1,m+k:m+2*k] = 1.
    identity = np.eye(n)
    ub = hstack((csr_matrix((2*n,m+2*k)),np.vstack((identity,-identity)),-np.ones((2*n,1))))
    fit = linprog(np.r_[np.zeros(m+2*k+n),1.],A_ub=ub,b_ub=np.zeros(2*n),
                  A_eq=np.vstack((eq,simplex)),b_eq=np.r_[np.zeros(len(mass)),1.,1.],
                  bounds=[(0,None)]*(m+2*k)+[(None,None)]*n+[(0,None)],method="highs",
                  options={"primal_feasibility_tolerance":1.e-9,"dual_feasibility_tolerance":1.e-9})
    if not fit.success:
        raise ArithmeticError(fit.message)
    np.testing.assert_allclose(eq@fit.x,0.,atol=1.e-6)
    np.testing.assert_allclose(simplex@fit.x,1.,atol=1.e-9)
    if min(fit.x[:m+2*k])< -1.e-8 or max(abs(fit.x[-n-1:-1]))>fit.fun+1.e-7:
        raise ArithmeticError("Invalid common hull witness")

    def replay(h):
        coeff = h@observable
        if abs(coeff)@widths>1+1.e-8:
            raise ValueError("Invalid common score normalization")
        # No finite baseline bound if even one permitted ball has positive weight.
        qvals,bvals = h@q,h@b
        if not np.isfinite(h).all():
            raise ValueError("Invalid pressure projection")
        maximum = float(np.max(h@a,initial=0.))
        if np.any(h@columns>0):
            return dict(qumond=qvals.tolist(),baryons=bvals.tolist(),max_positive_ball=maximum,gap=None)
        return dict(qumond=qvals.tolist(),baryons=bvals.tolist(),max_positive_ball=maximum,
                    gap=float(min(qvals)-max(bvals)) if maximum==0 else None)

    frozen = [replay(np.asarray(h)) for h in individual]
    h = fit.eqlin.marginals[:-2].copy()
    if fit.fun<=1.e-7:
        h.fill(0.)
    elif m:
        margin = max(0.,np.max(h@a))+1.e-12*max(1.,abs(h).sum())
        floor = a.min(axis=1)
        j = int(np.argmax(floor))
        if floor[j]>0:
            h[j] -= margin/floor[j]
        elif np.max(h@a)>=0:
            h.fill(0.)
    h /= max(1.,abs(h@observable)@widths)
    candidates = [(0.,np.zeros_like(h))]
    for weights in [h,*individual]:
        gap = replay(np.asarray(weights))["gap"]
        if gap is not None:
            candidates.append((gap,np.asarray(weights)))
    gap,h = max(candidates,key=lambda item:item[0])
    if gap>fit.fun+1.e-6:
        raise ArithmeticError("Inconsistent common projected gap")
    score = replay(h)
    coeff = h@observable
    endpoints = coeff*(v+np.array([[-1.],[1.]])*e)**2
    low,high = endpoints.min(axis=0).sum(),endpoints.max(axis=0).sum()
    floor,ceiling = min(score["qumond"]),max(score["baryons"])
    return dict(settings=list(labels),frozen=frozen,lower=gap,relaxed_optimum=float(fit.fun),
                window_weights=h.tolist(),rotation_weights=coeff[:n//2].tolist(),
                width_weights=coeff[n//2:].tolist(),scores=score,observed_interval=[float(low),float(high)],
                interval_test=interval_decision(score,[low,high]),
                precision=precision_ranges(score,coeff,v,e),
                midpoint=float((floor+ceiling)/2) if gap>SCORE_TOL else None,
                q_mixture=fit.x[m:m+k].tolist(),b_mixture=fit.x[m+k:m+2*k].tolist())
