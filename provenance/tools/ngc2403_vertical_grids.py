"""Matched-sphere forces for the symmetric periodic FR02 source, without dumps."""
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from ngc2403_fr02_periodic_boxes import KPC_CM, reflect, solve_disc
from ngc2403_frozen_bends import PAIR, frozen_bends
from ngc2403_vertical import RUNS, free_stellar_fit, compare, surface_flux, surface_inventory
from rar_zoom_spherical import matched_ranges, nesting_ranges

GRIDS = ((64, .125), (128, .125), (256, .125), (64, .0625), (128, .0625))
HEIGHTS = [.5, 1.]


def rings(phi, s, heights, length, time, dx, *, means=None):
    """Interpolate signed 4th-order force at upper rings using even potential parity."""
    n = len(phi)
    if (phi.shape != (n,n,n) or not np.all(np.isfinite(s)) or
            not 0 < min(heights) <= max(heights) < min(s) <= max(s) < n*dx*length/KPC_CM):
        raise ValueError("Invalid sampling domain")
    z = np.array([0.,*heights])[:,None,None]
    az = np.arange(64)*2*np.pi/64
    r = np.sqrt(s[None,:,None]**2-z*z)
    x,y = r*np.cos(az),r*np.sin(az)
    force = interpolate_force(phi,x,y,z,length,time,dx)
    radial = -force[0]*np.cos(az)-force[1]*np.sin(az)
    if means is not None:
        means.append(np.vstack([radial[0].mean(axis=-1),-force[2,1:].mean(axis=-1)]))
    inward = np.median(radial,axis=-1)
    return inward[0],inward[1:],np.median(-force[2,1:],axis=-1)


def interpolate_force(phi,x,y,z,length,time,dx):
    """Signed Cartesian accelerations in SI for broadcastable kpc coordinates."""
    n = len(phi)
    pos = np.stack(np.broadcast_arrays(x,y,z))*KPC_CM/(length*dx)-.5
    left = np.floor(pos).astype(int)
    frac = pos-left
    force = np.zeros_like(pos)
    for offsets in product((0,1),repeat=3):
        offset = np.array(offsets).reshape((3,)+(1,)*(pos.ndim-1))
        weight = np.prod(np.where(offset,frac,1-frac),axis=0)
        index = left+offset
        folded = list(reflect(index,n))
        for axis in range(3):
            def value(step):
                indices = folded.copy()
                indices[axis] = reflect(index[axis]+step,n)
                return phi[tuple(indices)]
            force[axis] += weight*(8*(value(-1)-value(1))-(value(-2)-value(2)))
    force *= length/(1200*dx*time**2)
    return force


def cylinder_flux(phi,length,time,dx,radii,zrange,order):
    return surface_flux(lambda x,y,z: interpolate_force(phi,x,y,z,length,time,dx),
                        len(phi)*dx*length/KPC_CM,radii,zrange,order)


def flux_inventory(phi,length,time,dx):
    return surface_inventory(lambda x,y,z: interpolate_force(phi,x,y,z,length,time,dx),
                             len(phi)*dx*length/KPC_CM,(PAIR["inner_kpc"],PAIR["outer_kpc"]))


def check_surfaces(fluxes,archive):
    """Compare individual face means before subtraction can cancel errors."""
    radii = np.asarray(archive["spherical_radii_kpc"])
    areas = []
    for key,idx in (("inner_kpc",[0,4,8]),("outer_kpc",[9,13,17])):
        np.testing.assert_array_equal(radii[idx],PAIR[key])
        a,_,b = PAIR[key]
        cap = (b*b-a*a)/2
        areas.append([a*.5,b*.5,cap,cap])
    area = np.array(areas)[None,:,None,:]
    errors = {}
    for model,actual in zip(("newtonian","qumond"),fluxes,strict=True):
        expected = np.array(archive["surface_flux_over_2pi_kpc2_m_s2"][model])
        if (expected.shape!=(2,2,2,4) or np.shape(actual)!=expected.shape
                or not np.isfinite([actual,expected]).all()):
            raise ValueError("Invalid archived annular surface")
        error = np.abs(actual-expected)/area
        np.testing.assert_allclose(error,0.,rtol=0,atol=1.e-18,err_msg=model)
        errors[model] = error.max(axis=(1,2)).tolist()
    return errors


def excess_flux(newton,qumond):
    """Recover 4 pi G times mean excess density contrast from complete surfaces."""
    terms = np.asarray(qumond)-np.asarray(newton)
    if terms.shape!=(2,2,2,4) or not np.isfinite(terms).all():
        raise ValueError("Invalid surface inventory")
    limits = [[PAIR[key][0],PAIR[key][2]] for key in ("inner_kpc","outer_kpc")]
    volume = np.array([.5*(b*b-a*a)*.5 for a,b in limits])
    source = terms.sum(axis=-1)/volume[None,:,None]/(KPC_CM/100)
    return dict(orders=[8,16],radial_edges_kpc=limits,height_edges_kpc=[[0.,.5],[.5,1.]],
                faces=["inner","outer","bottom","top"],flux_over_2pi_kpc2_m_s2=terms.tolist(),
                four_pi_G_delta_rho_s2=source.tolist(),quadrature_change_s2=(source[1]-source[0]).tolist())


def density_order(values, radial_edges, height_edges, *, mixture=False):
    """Minimum common surface-mean force tolerance for four monotone cell averages."""
    from scipy.optimize import linprog

    radial = np.asarray(radial_edges,float)
    height = np.asarray(height_edges,float)
    v = np.asarray(values,float)
    if mixture:
        if v.ndim!=3 or not len(v) or v.shape[1:]!=(2,2) or not np.isfinite(v).all():
            raise ValueError("Expected a sequence of complete density estimates")
        samples,v = v,v[0]
    if (radial.shape!=(2,2) or height.shape!=(2,2) or v.shape!=(2,2)
            or not np.isfinite([radial,height,v]).all() or np.any(np.diff(radial.ravel())<=0)
            or radial.min()<=0 or height[0,0]<0 or height[0,1]!=height[1,0]
            or np.any(height[:,1]<=height[:,0])):
        raise ValueError("Invalid density-order geometry")
    # Seven independent signed force means per annulus. The common cap
    # enters the adjacent volume averages with opposite orientations.
    response = np.zeros((4,14))
    for i,(a,b) in enumerate(radial):
        for j,(lo,hi) in enumerate(height):
            k = 7*i
            row = response[2*i+j]
            row[k+2*j:k+2*j+2] = np.array([-a,b])/(.5*(b*b-a*a))
            row[k+4+j:k+6+j] = np.array([-1.,1.])/(hi-lo)
    # Upper minus lower at fixed radius, then outer minus inner at fixed height.
    order = np.eye(4)[[1,3,2,3]]-np.eye(4)[[0,2,0,1]]
    delta = order@v.ravel()
    rhs = delta*(KPC_CM/100)
    matrix = order@response
    if mixture:
        return common_order(samples.reshape(-1,4)@order.T*(KPC_CM/100),matrix)
    individual = np.maximum(rhs,0.)/np.sum(abs(matrix),axis=1)
    budget = 0.
    if np.max(rhs)>0:
        # Raise each mean to the maximum of its descendants. A longest
        # path has two edges. Each row has its own two radial walls, so
        # 2 max(rhs) / min(wall gain) suffices even with every cap fixed.
        force_scale = float(individual.max())
        limits = np.sum(abs(matrix),axis=1)
        wall_gain = np.min(2/(radial[:,1]-radial[:,0]))
        cap = 1+2*max(rhs)/(force_scale*wall_gain)
        target = np.maximum(rhs/force_scale,-cap*limits)
        eye = np.eye(14)
        fit = linprog(np.r_[np.zeros(14),1.],
                      A_ub=np.vstack((np.column_stack((matrix,np.zeros(4))),
                                      np.column_stack((np.vstack((eye,-eye)),-np.ones(28))))),
                      b_ub=np.r_[-target,np.zeros(28)],bounds=[(None,None)]*14+[(0,None)],
                      method="highs")
        if not fit.success:
            raise ArithmeticError(fit.message)
        budget = float(fit.fun*force_scale)
        dual = -fit.ineqlin.marginals[:4]
        if (fit.fun>cap or min(dual)<-1.e-9 or np.sum(abs(dual@matrix))>1+1.e-8
                or max(abs(fit.x[:-1]))>fit.fun+1.e-8
                or np.max(matrix@fit.x[:-1]+target)>1.e-8
                or abs(dual@target-fit.fun)>1.e-8*max(1.,fit.fun)):
            raise ArithmeticError("Inconsistent shared-face tolerance")
    return dict(differences_s2=delta.tolist(),single_floor_m_s2=individual.tolist(),
                joint_floor_m_s2=budget)


def common_order(rhs,matrix):
    """Fit one convex combination of whole grids, with a common dual contrast."""
    from scipy.optimize import linprog

    n = len(rhs)
    scale = float(np.max(abs(rhs)))
    if scale == 0:
        scale = 1.
    data = rhs/scale
    # Variables are the 14 force changes, the tolerance and n mixture weights.
    eye = np.eye(14)
    bounds = np.column_stack((np.vstack((eye,-eye)),-np.ones(28),np.zeros((28,n))))
    constraints = np.column_stack((matrix,np.zeros(4),data.T))
    fit = linprog(np.r_[np.zeros(14),1.,np.zeros(n)],
                  A_ub=np.vstack((constraints,bounds)),b_ub=np.zeros(32),
                  A_eq=[np.r_[np.zeros(15),np.ones(n)]],b_eq=[1.],
                  bounds=[(None,None)]*14+[(0,None)]*(n+1),method="highs")
    if not fit.success:
        raise ArithmeticError(fit.message)
    weights = np.maximum(fit.x[15:],0.)
    weights /= weights.sum()
    y = np.maximum(-fit.ineqlin.marginals[:4],0.)
    y /= max(1.,np.sum(abs(y@matrix)))
    scores = data@y
    lower = max(0.,float(scores.min()))
    if (not np.isfinite([lower,fit.fun,*weights,*scores]).all()
            or max(abs(fit.x[:14]))>fit.fun+1.e-8
            or max(matrix@fit.x[:14]+weights@data)>1.e-8
            or abs(fit.fun-lower)>1.e-8):
        raise ArithmeticError("Inconsistent common density contrast")
    return dict(mixture_weights=weights.tolist(),contrast_weights_kpc=y.tolist(),
                contrast_m_s2=(scores*scale).tolist(),common_floor_m_s2=lower*scale,
                fitted_tolerance_m_s2=float(fit.fun*scale),scale_m_s2=scale)


def flux_ranges(grids):
    """Extrema for each fixed volume across quadratures and mesh settings."""
    if set(grids)!=set(GRIDS):
        raise ValueError("Incomplete flux sequence")
    rows = [grids[k]["annular_flux"] for k in GRIDS]
    for row in rows:
        for key in ("orders","radial_edges_kpc","height_edges_kpc","faces"):
            np.testing.assert_array_equal(row[key],rows[0][key])
    values = np.array([row["four_pi_G_delta_rho_s2"] for row in rows])
    if values.shape!=(len(GRIDS),2,2,2) or not np.isfinite(values).all():
        raise ValueError("Missing flux estimate")
    low,high = values.min(axis=(0,1)),values.max(axis=(0,1))
    tests = [[density_order(v,row["radial_edges_kpc"],row["height_edges_kpc"]) for v in pair]
             for row,pair in zip(rows,values,strict=True)]
    floors = np.array([[test["joint_floor_m_s2"] for test in group] for group in tests])
    common = density_order(values.reshape(-1,2,2),rows[0]["radial_edges_kpc"],
                           rows[0]["height_edges_kpc"],mixture=True)
    for key in ("mixture_weights","contrast_m_s2"):
        common[key] = np.asarray(common[key]).reshape(floors.shape).tolist()
    return dict(min_s2=low.tolist(),max_s2=high.tolist(),
                density_order=dict(grid_order=GRIDS,orders=rows[0]["orders"],tests=tests,common=common,
                                   minimum_joint_floor_m_s2=float(floors.min())),
                minimum_four_pi_G_background_s2=np.maximum(0.,-high).tolist())


def sensitivity(grids):
    """Bounds over the sampled excess ranges only, with each component free."""
    if set(grids)!=set(GRIDS):
        raise ValueError("Incomplete grid comparison")
    base = grids[GRIDS[0]]
    for row in grids.values():
        for key in ('spherical_radii_kpc','heights_kpc'):
            np.testing.assert_array_equal(row[key],base[key])
    p = np.asarray(base['heights_kpc'])[:,None]/np.asarray(base['spherical_radii_kpc'])
    mid,radial,vert = [np.array([grids[k][field] for k in GRIDS]) for field in
                       ('midplane_excess_m_s2','even_radial_excess_m_s2','vertical_excess_m_s2')]
    shapes = matched_ranges(base['spherical_radii_kpc'],base['heights_kpc'],mid,radial,vert)
    # Equal spherical radius does not mean equal cylindrical radius across heights.
    s = np.asarray(base['spherical_radii_kpc'])
    nesting = nesting_ranges(s*np.sqrt(1-p*p),np.broadcast_to(np.asarray(base['heights_kpc'])[:,None],p.shape),
                             radial,vert,margin=True)
    lo = vert.min(0)-p*mid.max(0)
    hi = vert.max(0)-p*mid.min(0)
    floor = np.maximum(0,np.maximum(lo,-hi))/(1+p)
    residual = {key:np.array(row['vertical_residual_m_s2']) for key,row in grids.items()}
    changes = {}
    for a,b in ((0,1),(1,2),(3,4),(0,3),(1,4)):
        changes[f'{a}_to_{b}'] = (residual[GRIDS[b]]-residual[GRIDS[a]]).tolist()
    return dict(grid_order=GRIDS,spheroid_nesting=nesting,shape_ranges=shapes,delta_residual_m_s2=changes,
                residual_min_m_s2=lo.tolist(),residual_max_m_s2=hi.tolist(),
                spherical_pair_error_floor_m_s2=floor.tolist())


def crosscheck(row, archive, label, length, time):
    """Require compiled and reflected fields to agree before enlarging the box."""
    if (row["box_kpc"],row["cell_kpc"])!=GRIDS[0]:
        raise ValueError("Expected the original box and mesh")
    for key in ("spherical_radii_kpc","heights_kpc","cylindrical_radii_kpc"):
        np.testing.assert_array_equal(row[key],archive[key])
    errors = {}
    for model,meta,digest in zip(("newtonian","qumond"),archive["inputs"],RUNS[label][1:],strict=True):
        if meta["snapshot_sha256"]!=digest or meta["nmesh"]!=512 or meta["boxlen_code"]!=1:
            raise ValueError("Wrong compiled force parent")
        np.testing.assert_allclose([meta["unit_length_cm"],meta["unit_time_s"],meta["dx_kpc"]],
                                   [length,time,.125],rtol=1.e-12,atol=0)
        for component in ("midplane","radial","restoring"):
            key = f"{model}_{component}_m_s2"
            actual,expected = np.asarray(row[key]),np.asarray(archive[key])
            if actual.shape!=expected.shape or not np.isfinite([actual,expected]).all():
                raise ValueError("Invalid component array")
            errors[key] = float(np.max(abs(actual-expected)))
            np.testing.assert_allclose(actual,expected,rtol=0,atol=1.e-18,err_msg=key)
    return errors


def run(workers):
    archive = json.loads(Path("compiled/vertical.json").read_text())
    if set(archive)!=set(RUNS):
        raise ValueError("Expected both archived stellar normalizations")
    root = Path(__file__).resolve().parents[1]/'results'
    src = root/'rar_ngc2403_fr02_recovery_20261108/gate512'
    ref = root/'ngc2403_ml_newton_1284238'
    contract = json.loads((src/'source_contract.json').read_text())
    length = contract['unit_length_cm']
    time = json.loads((ref/'summary.json').read_text())['newtonian_fields'][0]['unit_time_s']
    stars,gas = [np.loadtxt(src/name,skiprows=1) for name in ('star_profile_code.dat','hi_profile_code.dat')]
    table = np.genfromtxt(ref/'comparison.csv',delimiter=',',names=True)
    s = table['radius_kpc']
    if len(s)!=64 or not np.all(np.diff(s)>0) or not np.isclose(length/KPC_CM,64):
        raise ValueError("Changed FR02 reference")
    means = {}
    by_label = {label:{} for label in RUNS}
    masses_by_label = {label:{} for label in RUNS}
    for box,width in GRIDS:
        for ml,label in ((.5,'05'),(.7,'07')):
            grids = by_label[label]
            mass_at_width = masses_by_label[label]
            dx = width/64
            fields,fluxes = [],[]
            pair = means[label,box,width] = []
            def capture(phi,speed):
                values = rings(phi,s,HEIGHTS,length,time,dx,means=pair)
                np.testing.assert_allclose(np.sqrt(values[0]*s*KPC_CM/100)/1000,speed,
                                           rtol=0,atol=1.e-7)
                fields.append(values)
                fluxes.append(flux_inventory(phi,length,time,dx))
            masses,vb,vq = solve_disc(stars,gas,contract,ml,int(box/(2*width)),s,time,
                                      workers,dx=dx,sample_field=capture)
            np.testing.assert_allclose(masses,mass_at_width.setdefault(width,masses),rtol=1.e-12,atol=0)
            if (box,width)==GRIDS[0]:
                for model,v in [('newton',vb),('qumond',vq)]:
                    np.testing.assert_allclose(v,table[model+'_ml'+label],rtol=0,atol=1.e-5)
            grids[box,width] = dict(box_kpc=box,cell_kpc=width,masses_msun=masses,
                                    annular_flux=excess_flux(*fluxes),**compare(s,HEIGHTS,*fields))
            if (box,width)==GRIDS[0]:
                baseline = grids[box,width]
                for model,actual in zip(("newtonian","qumond"),pair,strict=True):
                    np.testing.assert_allclose(actual,archive[label]["mean_midplane_and_vertical_m_s2"][model],
                                               rtol=0,atol=1e-18)
                baseline["compiled_face_max_error_m_s2"] = check_surfaces(fluxes,archive[label])
                errors = crosscheck(baseline,archive[label],label,length,time)
                baseline['compiled_max_abs_error_m_s2'] = errors
                print(label,errors,flush=True)
            print(ml,box,width,masses,flush=True)
    for ml,label in ((.5,'05'),(.7,'07')):
        grids = by_label[label]
        bends = frozen_bends(root,s,[grids[k] for k in GRIDS],compare_mesh=True)
        fits = []
        for target_grid,model_grid in product(GRIDS,repeat=2):
            target = means[(label,)+target_grid][1]
            lo,hi = (means[(key,)+model_grid][0] for key in ("05","07"))
            fits.append(dict(qumond_grid=target_grid,newtonian_grid=model_grid,
                             **free_stellar_fit(s,HEIGHTS,target,lo,hi)))
        for key in GRIDS:
            grids[key]["mean_midplane_and_vertical_m_s2"] = {
                name:v.tolist() for name,v in zip(("newtonian","qumond"),means[(label,)+key],strict=True)}
        with open(f'grids_ml{label}.json','x') as stream:
            json.dump(dict(ml=ml,free_stellar_fits=fits,frozen_bends=bends,annular_ranges=flux_ranges(grids),grids=[grids[k] for k in GRIDS],**sensitivity(grids)),
                      stream,allow_nan=False,indent=2)


if __name__=='__main__':
    run(int(sys.argv[1]))
