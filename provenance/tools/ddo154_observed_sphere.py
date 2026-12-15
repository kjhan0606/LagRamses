"""Fit the native rotation and line-width intervals with one declining spherical halo."""

import numpy as np
from scipy.optimize import linprog


def dual_floor(eq, rhs, observable, base, down, up, eta, beta):
    """Repair reduced costs for *every* nonnegative variable before quoting a lower bound."""
    # eq X = rhs, -t down <= observable X - base <= t up, X >= 0.
    # For beta O >= eta E and sum(beta+ up + beta- down) <= 1,
    # eta rhs - beta base <= beta (O X - base) <= t.
    scale = np.sum(observable,axis=0)
    if np.any(scale<=0):
        raise ValueError("A column has no positive observable response")
    deficit = eta@eq-beta@observable
    margin = 1.e-13*(np.abs(eta)@abs(eq)+np.abs(beta)@observable)
    need = np.maximum(0.,(deficit+margin)/scale)
    # The rotation block is an identity. A weak line-width response to a
    # ball must not shift all 21 rotation weights as well. Measure the
    # original uniform repair on the same dual solution for comparison.
    n = len(beta)//2
    uniform = beta+need.max()
    old_norm = np.maximum(uniform,0.)@up+np.maximum(-uniform,0.)@down
    old_lower = max(0.,float((eta@rhs-uniform@base)/(max(1.,old_norm)*(1+1.e-13))))
    width_shift = float(need[n:].max())
    beta = beta+np.r_[need[:n],np.full(n,width_shift)]
    norm = np.maximum(beta,0.)@up+np.maximum(-beta,0.)@down
    factor = max(1.,float(norm))*(1+1.e-13)
    eta,beta = eta/factor,beta/factor
    if (np.any(eta@eq>beta@observable) or
            np.maximum(beta,0.)@up+np.maximum(-beta,0.)@down>1):
        raise ArithmeticError("Invalid spherical fit certificate")
    lower = float(eta@rhs-beta@base)
    if lower<=0:
        lower,eta,beta = 0.,np.zeros_like(eta),np.zeros_like(beta)
    return dict(lower=lower,window_weights=eta.tolist(),native_weights=beta.tolist(),
                rotation_repair_max=float(need[:n].max()),width_repair=width_shift,
                uniform_lower=old_lower)


def observed_sphere(mass,pressure,baryons,edges,basis,rows,inclination=67.9):
    """Compare isotropic and free in-plane stress with the same nonnegative halo cone."""
    mass,pressure,edges,basis,rows = map(np.asarray,(mass,pressure,edges,basis,rows))
    radial,vertical = map(np.asarray,baryons)
    n = len(radial)
    if (not n or not 0<inclination<90 or not len(edges) or edges.ndim!=1 or min(edges)<=0
            or np.any(np.diff(edges)<=0) or mass.ndim!=2 or not len(mass) or mass.shape[1]!=n
            or mass.shape!=pressure.shape or np.any(mass<0) or basis.shape!=(2*n,len(edges))
            or rows.ndim!=2 or rows.shape[0]!=n or rows.shape[1]<10 or np.any(basis<=0)
            or vertical.shape!=(n,) or radial.shape!=(n,) or min(vertical)<=0 or min(radial)<=0
            or not all(np.isfinite(x).all() for x in (mass,pressure,edges,basis,rows,radial,vertical))):
        raise ValueError("Expected finite positive column moments and matched native profiles")
    np.testing.assert_allclose(mass.sum(axis=1),1.,rtol=1.e-12,atol=0.)
    v,ev,d,ed = rows[:,[2,3,8,9]].T
    speed,error = np.r_[v,d],np.r_[ev,ed]
    if min(error)<=0 or min(speed-error)<=0:
        raise ValueError("Require strictly positive speeds and errors")
    down,up = error*(2*speed-error),error*(2*speed+error)
    norm = basis.max(axis=0)
    a,z = np.split(basis/norm,2)
    s = np.sin(np.deg2rad(inclination))**2
    c = np.cos(np.deg2rad(inclination))**2
    out = dict(inclination_deg=inclination)
    for mode in ("isotropic","variable_ratio"):
        # Unknowns are squared rotation, optional radial variance, and ball weights.
        # In both cases v_R and v_phi have equal random variances.
        iso = mode=="isotropic"
        unit = np.eye(n)
        if iso:
            eq = np.column_stack((mass, pressure@z-mass@a))
            rhs = mass@radial-pressure@vertical
            width = z
            offset = vertical
        else:
            eq = np.column_stack((mass,pressure,-mass@a))
            rhs = mass@radial
            width = np.column_stack((s*unit,c*z))
            offset = c*vertical
        observable = np.block([[unit,np.zeros_like(width)],[np.zeros_like(unit),width]])
        base = speed**2-np.r_[np.zeros(n),offset]
        inequalities = np.column_stack((np.vstack((observable,-observable)),-np.r_[up,down]))
        trials = []
        for units in (1.,4096.):
            # Change only the units of the halo coefficients. Scaling
            # gives small dual residuals less leverage on the bound.
            scale = np.ones(eq.shape[1]+1)
            scale[-len(edges)-1:-1] = units
            fit = linprog(np.r_[np.zeros(eq.shape[1]),1.],A_ub=inequalities*scale,b_ub=np.r_[base,-base],
                          A_eq=np.column_stack((eq,np.zeros(len(eq))))*scale,b_eq=rhs,method="highs",
                          options={"primal_feasibility_tolerance":1.e-9,"dual_feasibility_tolerance":1.e-9})
            if not fit.success:
                raise ArithmeticError(f"Observed spherical fit failed in {mode}: {fit.message}")
            left,right = np.split(fit.ineqlin.marginals,2)
            cert = dual_floor(eq,rhs,observable,base,down,up,fit.eqlin.marginals,right-left)
            trials.append(dict(units=units,minimum=float(fit.fun),lower=cert["lower"],
                               uniform_lower=cert["uniform_lower"],width_shift=cert["width_repair"]))
            if fit.fun-cert["lower"]<5.e-7*max(1.,fit.fun):
                break
        x = np.maximum(fit.x[:-1]*scale[:-1],0.)
        coeff = x[-len(edges):]/norm
        used = coeff>0
        ga,gz = np.split(basis[:,used]@coeff[used],2)
        total_z = vertical+gz
        u = total_z if iso else x[n:2*n]
        w = s*u+c*total_z
        residual = mass@(x[:n]-radial-ga)+pressure@u
        np.testing.assert_allclose(residual,0.,rtol=0.,atol=1.e-6)
        diff = np.r_[x[:n],w]-speed**2
        np.testing.assert_allclose(diff,observable@x-base,rtol=1.e-9,atol=1.e-7)
        upper = float(np.max(np.maximum(diff/up,-diff/down)))
        lower = cert["lower"]
        if (not np.isfinite([lower,upper,fit.fun]).all() or lower>fit.fun+1.e-7
                or fit.fun>upper+1.e-7 or abs(lower-upper)>1.e-6*max(1.,upper)):
            raise ArithmeticError(f"{mode} upper={upper} inconsistent halo fit bounds {trials}")
        decision = "inside" if upper<1-1.e-7 else "outside" if lower>1+1.e-7 else "unresolved"
        out[mode] = dict(**cert,upper=upper,status=decision,trials=trials,ball_radii_kpc=edges[used].tolist(),
                         ball_force_per_radius_v2_kpc2=coeff[used].tolist(),
                         rotation_kms=np.sqrt(x[:n]).tolist(),projected_dispersion_kms=np.sqrt(w).tolist(),
                         radial_over_vertical_variance=(u/total_z).tolist(),
                         max_window_residual_v2=float(max(abs(residual))))
    if out["variable_ratio"]["lower"]>out["isotropic"]["upper"]+1.e-7:
        raise ArithmeticError("Relaxing the stress constraint increased the minimum")
    return out


def replay(fit,mass,pressure,baryons,edges,basis,rows):
    """Check the halo and its lower bound in physical units after serialization."""
    mass,pressure,edges,basis,rows = map(np.asarray,(mass,pressure,edges,basis,rows))
    v,ev,d,ed = rows[:,[2,3,8,9]].T
    y,e = np.r_[v,d],np.r_[ev,ed]
    up,down = e*(2*y+e),e*(2*y-e)
    s = np.sin(np.deg2rad(fit["inclination_deg"]))**2
    c = np.cos(np.deg2rad(fit["inclination_deg"]))**2
    for mode in ("isotropic","variable_ratio"):
        saved = fit[mode]
        radii = np.asarray(saved["ball_radii_kpc"])
        active = np.searchsorted(edges,radii)
        coeff = np.asarray(saved["ball_force_per_radius_v2_kpc2"])
        if (np.any(active>=len(edges)) or not np.array_equal(edges[active],radii)
                or np.any(np.diff(radii)<=0) or coeff.shape!=radii.shape
                or not np.isfinite(coeff).all() or np.any(coeff<=0)):
            raise ValueError("Invalid halo certificate")
        g,z = np.split(np.concatenate(baryons)+basis[:,active]@coeff,2)
        k,rx,wd = (np.asarray(saved[name]) for name in
                   ("radial_over_vertical_variance","rotation_kms","projected_dispersion_kms"))
        if (not np.isfinite([k,rx,wd]).all() or np.any(np.array([k,rx,wd])<0)
                or (mode=="isotropic" and np.any(k!=1.))):
            raise ValueError("Invalid kinematic witness")
        np.testing.assert_allclose(mass@(rx**2-g)+pressure@(k*z),0.,rtol=0.,atol=1.e-6)
        np.testing.assert_allclose(wd**2,z*(s*k+c),rtol=1.e-10,atol=1.e-8)
        delta = np.r_[rx,wd]**2-y**2
        upper = np.max(np.maximum(delta/up,-delta/down))
        np.testing.assert_allclose(upper,saved["upper"],rtol=1.e-10,atol=1.e-8)
        eta,beta = (np.asarray(saved[key]) for key in ("window_weights","native_weights"))
        a,b = np.split(beta,2)
        mg,pu = eta@mass,eta@pressure
        # Eliminate the window constraints. The coefficients of all
        # unknown nonnegative moments must have the correct sign.
        wz = b-pu if mode=="isotropic" else c*b
        if (np.any(a<mg-1.e-12) or (mode=="variable_ratio" and np.any(s*b<pu-1.e-12))
                or np.any(np.r_[mg,wz]@basis < -1.e-12*basis.max(axis=0))
                or np.maximum(beta,0.)@up+np.maximum(-beta,0.)@down>1+1.e-12):
            raise ArithmeticError("Invalid native lower bound")
        lower = mg@baryons[0]+wz@baryons[1]-beta@(y**2)
        np.testing.assert_allclose(lower,saved["lower"],rtol=1.e-10,atol=1.e-8)
        status = "inside" if upper<1-1.e-7 else "outside" if lower>1+1.e-7 else "unresolved"
        if lower>upper+1.e-7 or status!=saved["status"]:
            raise ArithmeticError("Inconsistent observed fit decision")


def from_columns(report,table,gas,grids):
    """Read back the saved baryon moments. No potential or force solve is required."""
    import json
    from ddo154_vertical import quadrature, verify_balance
    from ddo154_balance import kernels
    from ddo154_column import sphere_basis
    verify_balance(report,table,grids)
    scale = 4040*np.pi/648000
    rows = table[3:24]
    r = scale*rows[:,0]
    np.testing.assert_allclose(r,scale*np.arange(60,361,15),rtol=0.,atol=1.e-12)
    operators = [kernels(r,gas*np.array([64.,1.]),r[4:17:2],width*scale) for width in (30,60)]
    mass,pressure = (np.vstack(items) for items in zip(*operators))
    results = []
    for case in report["settings"]:
        h,box,n = (case[k] for k in ("height_kpc","box_kpc","mesh"))
        saved = case["balance"]
        np.testing.assert_allclose(saved["radius_kpc"],r,rtol=0.,atol=1.e-12)
        np.testing.assert_allclose(case["cell_kpc"],box/n,rtol=0.,atol=1.e-12)
        z,weights = quadrature(h,box/n)
        edges,basis = sphere_basis(r,z,weights)
        baryons = tuple(saved["baryons"][k] for k in ("gravity_v2","required_dispersion2"))
        fixed = saved["joint_support"]
        inclination = fixed["qumond"]["inclination_deg"]
        fit = observed_sphere(mass,pressure,baryons,edges,basis,rows,inclination)
        replay(json.loads(json.dumps(fit,allow_nan=False)),mass,pressure,baryons,edges,basis,rows)
        for model,result in fixed.items():
            if result["inclination_deg"]!=inclination:
                raise ValueError("Different inclinations for the same observation")
            if model=="qumond":
                continue
            # Each nominal NFW halo is an admissible declining density.
            for mode in ("isotropic","variable_ratio"):
                if fit[mode]["lower"]>result[mode].get("dilation_v2",np.inf)+1.e-6:
                    raise ArithmeticError("General halo bound excludes a nominal NFW witness")
        results.append(dict(height_kpc=h,box_kpc=box,mesh=n,ball_count=len(edges),**fit))
    return dict(radius_kpc=r.tolist(),half_widths_arcsec=[30,60],settings=results)
