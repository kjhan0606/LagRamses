"""Sample archived 64 kpc FR02 force pairs at identical spherical radii."""
import json
from pathlib import Path

import numpy as np

from ngc2403_lagr_rar import BASE, CM_PER_KPC, M_PER_KPC, read_uniform, trilinear
from rar_zoom_spherical import fit, shape_floor, nesting_ranges

RUNS = {
    "05": ("ngc2403_fr02_uniform512_456162",
           "0d47f5c5cba2d07f4c3a3cf563b48efe0bf0f58116ad00b90f4dcb8b69c034eb",
           "2f87ac0df205e5efb16751270736d1e5fdacc41cd292cda8d032920dcd0fd013"),
    "07": ("ngc2403_fr02_ml07_uniform512_457508",
           "d04620736dbc053c779cb38cf8e8a306b5e24c969c4041ef9c18eaf2c2251a2b",
           "36ab7a594437ecaa41e2da40babaa5fe2b555c8a6a1fd1217a4c50690e2f0ca5")
}


def surface_flux(force,extent,radii,zrange,order):
    """Inward flux divided by 2 pi on an upper annular slab, in kpc^2 m/s^2."""
    a,b = radii
    lo,hi = zrange
    if not (0<a<b and 0<=lo<hi and max(b,hi)<extent
            and order>=2):
        raise ValueError("Invalid annular slab")
    nodes,weights = np.polynomial.legendre.leggauss(order)
    angle = 2*np.pi*np.arange(8*order)/(8*order)
    c,s = np.cos(angle),np.sin(angle)
    r = (a+b+(b-a)*nodes[:,None])/2
    z = (lo+hi+(hi-lo)*nodes[:,None])/2
    def wall(radius):
        gx,gy,_ = force(radius*c,radius*s,z)
        return radius*(hi-lo)/2*(weights@(-gx*c-gy*s).mean(axis=1))
    def cap(height):
        gz = force(r*c,r*s,height)[2]
        return (b-a)/2*(weights@(-r*gz).mean(axis=1))
    return np.array([-wall(a),wall(b),-cap(lo),cap(hi)])


def surface_inventory(force,extent,pairs):
    return np.array([[[surface_flux(force,extent,(r[0],r[2]),z,order)
                       for z in ((0.,.5),(.5,1.))]
                      for r in pairs] for order in (8,16)])


def compiled_flux(field,meta,s):
    """Integrate the archived Cartesian forces directly, without reflection."""
    length = meta["unit_length_cm"]
    def force(x,y,z):
        xyz = np.stack(np.broadcast_arrays(x,y,z),axis=-1)
        pts = .5+xyz.reshape(-1,3)*CM_PER_KPC/length
        values = trilinear(field,pts,1.)*length/meta["unit_time_s"]**2/100.
        return values.reshape((3,)+xyz.shape[:-1])
    return surface_inventory(force,.5*length/CM_PER_KPC,(s[[0,4,8]],s[[9,13,17]]))


def sample(field,meta,s,heights,*,means=None):
    """Return midplane radial, even radial and odd restoring ring medians in SI."""
    if not np.all((s>max(heights))&(s<.5*meta["unit_length_cm"]/CM_PER_KPC)):
        raise ValueError("Sphere outside interpolation domain")
    phi = np.arange(64)*2*np.pi/64
    z = np.array([0.,*heights,*(-np.asarray(heights))])[:,None,None]
    r = np.sqrt(s[None,:,None]**2-z**2)
    xyz = np.stack(np.broadcast_arrays(r*np.cos(phi),r*np.sin(phi),z),axis=-1)
    pts = .5+xyz.reshape(-1,3)*CM_PER_KPC/meta["unit_length_cm"]
    g = trilinear(field,pts,1.).T.reshape(xyz.shape)*meta["unit_length_cm"]/meta["unit_time_s"]**2/100.
    inward = -g[...,0]*np.cos(phi)-g[...,1]*np.sin(phi)
    m = len(heights)+1
    even = .5*(inward[1:m]+inward[m:])
    odd = .5*(g[m:,...,2]-g[1:m,...,2])
    if means is not None:
        means.append(np.vstack([inward[0].mean(axis=-1),odd.mean(axis=-1)]))
    return tuple(np.median(x,axis=-1) for x in (inward[0],even,odd))


def compare(s,heights,b,q):
    mid,radial,vertical = [u-v for u,v in zip(q,b,strict=True)]
    p = np.asarray(heights)[:,None]/s
    t = np.sqrt(1-p*p)
    residual = vertical-p*mid
    # A single spherical amplitude per sphere. Any two component intervals
    # must overlap, even without a monotone density requirement.
    lower = np.abs(residual)/(1+p)
    r = np.broadcast_to(s,p.shape).ravel()
    radii = np.r_[s,r]
    proj = np.r_[np.ones_like(s),p.ravel()]
    target = np.r_[mid,vertical.ravel()]
    fits = dict(midplane=fit(s,np.ones_like(s),mid),
                with_vertical=fit(radii,proj,target),
                full=fit(np.r_[radii,r],np.r_[proj,t.ravel()],np.r_[target,radial.ravel()]))
    if fits["with_vertical"]["min_component_error_m_s2"]+1.e-12*np.max(abs(target))<lower.max():
        raise ValueError("Inconsistent spherical fit")
    shape = shape_floor(s,mid,s*t,np.asarray(heights)[:,None],radial,vertical,matched=True)
    nesting = nesting_ranges(s*t,np.broadcast_to(np.asarray(heights)[:,None],p.shape),
                             radial[None],vertical[None],margin=True)
    components = {}
    for name,values in (("newtonian",b),("qumond",q)):
        for key,value in zip(("midplane","radial","restoring"),values,strict=True):
            components[f"{name}_{key}_m_s2"] = value.tolist()
    return dict(**components,spheroid_nesting=nesting,constant_shape=shape,spherical_radii_kpc=s.tolist(),heights_kpc=list(heights),cylindrical_radii_kpc=(s*t).tolist(),
                midplane_excess_m_s2=mid.tolist(),even_radial_excess_m_s2=radial.tolist(),
                vertical_excess_m_s2=vertical.tolist(),spherical_vertical_m_s2=(p*mid).tolist(),
                vertical_residual_m_s2=residual.tolist(),pair_error_floor_m_s2=lower.tolist(),fits=fits)


def free_stellar_fit(s, heights, target, low, high):
    """Fit one Newtonian stellar M/L and a decreasing spherical halo to ring means."""
    from scipy.optimize import linprog
    s,h = np.asarray(s,float),np.asarray(heights,float)
    fields = np.asarray([target,low,high],float)
    if (s.ndim!=1 or h.ndim!=1 or not len(s) or not len(h)
            or fields.shape!=(3,1+len(h),len(s)) or not np.isfinite(fields).all()
            or not np.isfinite(s).all() or not np.isfinite(h).all()
            or not np.all(np.diff(s)>0) or not 0<h.min()<=h.max()<s[0]):
        raise ValueError("Invalid matched sphere means")
    # Nonnegative density drops generate a sum of uniform spheres.
    # Each column is normalized to unit acceleration at its own edge.
    kernel = np.minimum(s[:,None]/s[None,:],(s[None,:]/s[:,None])**2)
    projection = np.vstack([np.ones_like(s),h[:,None]/s])
    halo = (projection[:,:,None]*kernel).reshape(-1,len(s))
    scale = float(np.max(abs(fields)))
    if not scale>0:
        raise ValueError("No acceleration scale")
    q,b0,b1 = fields.reshape(3,-1)/scale
    design = np.column_stack([b1-b0,halo])
    rhs = q-b0
    signed = np.vstack([design,-design])
    result = linprog(np.r_[np.zeros(len(s)+1),1.],
                     A_ub=np.column_stack([signed,-np.ones(len(signed))]),
                     b_ub=np.r_[rhs,-rhs],bounds=[(0,1)]+[(0,None)]*(len(s)+1),
                     method="highs",options=dict(primal_feasibility_tolerance=1e-9,
                                                 dual_feasibility_tolerance=1e-9))
    if not result.success:
        raise ValueError(result.message)
    x = result.x[:-1]
    residual = (rhs-design@x).reshape(projection.shape)
    error = float(np.max(abs(residual)))
    if abs(error-result.fun)>1e-8 or min(x)<-1e-9 or x[0]>1+1e-9:
        raise ArithmeticError("Invalid minimax fit")
    return dict(stellar_ml=float(.5+.2*x[0]),max_error_m_s2=scale*error,
                halo_midplane_m_s2=(scale*(kernel@x[1:])).tolist(),
                target_minus_model_m_s2=(scale*residual).tolist())


def run():
    table = np.genfromtxt(Path(__file__).resolve().parents[1]/"results/ngc2403_ml_newton_1284238/comparison.csv",
                          delimiter=",",names=True)
    s = table["radius_kpc"]
    heights = [.5,1.]
    if len(s)!=64 or not np.all(np.diff(s)>0):
        raise ValueError("Unexpected archived rings")
    results = {}
    for label,(name,hb,hq) in RUNS.items():
        root = BASE/"runs"/name
        if not (root/"COMPLETE").exists() or (root/"FAILED").exists():
            raise ValueError("Incomplete parent")
        fields,metadata = [],[]
        surfaces = {}
        means = []
        for model,column,digest in (("newtonian","newton",hb),("qumond","qumond",hq)):
            field,meta = read_uniform(root/model,oct_block=65536)
            if (meta["snapshot_sha256"]!=digest or meta["boxlen_code"]!=1 or meta["nmesh"]!=512
                    or not np.isclose(meta["dx_kpc"],.125,rtol=1.e-12,atol=0.)):
                raise ValueError("Changed force archive")
            values = sample(field,meta,s,heights,means=means)
            surfaces[model] = compiled_flux(field,meta,s).tolist()
            del field
            v = np.sqrt(values[0]*s*M_PER_KPC)/1000
            np.testing.assert_allclose(v,table[column+"_ml"+label],rtol=0,atol=1.e-6)
            fields.append(values)
            metadata.append(meta)
        results[label] = dict(inputs=metadata,surface_flux_over_2pi_kpc2_m_s2=surfaces,**compare(s,heights,*fields))
        results[label]["mean_midplane_and_vertical_m_s2"] = {
            key:v.tolist() for key,v in zip(("newtonian","qumond"),means,strict=True)}
    lo,hi = (results[key]["mean_midplane_and_vertical_m_s2"]["newtonian"] for key in ("05","07"))
    for row in results.values():
        row["free_stellar_fit"] = free_stellar_fit(s,heights,row["mean_midplane_and_vertical_m_s2"]["qumond"],lo,hi)
    with open("vertical.json","x") as stream:
        json.dump(results,stream,allow_nan=False,indent=2)


if __name__=="__main__":
    run()
