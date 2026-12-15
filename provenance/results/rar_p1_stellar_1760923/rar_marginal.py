"""Shape and curvature with fixed marginal errors and no specified ring correlations.

Inputs are archived Paper I data. Run in a new directory with Python, NumPy and
SciPy. No masked velocities, source images or simulation snapshots are used.
"""
from pathlib import Path
from itertools import combinations
from hashlib import sha256
import csv
import json
import numpy as np
from scipy.optimize import linprog

from rar_ring_projection import nfw, G, KPC

DATA = Path(__file__).resolve().parents[1]/"results"
RINGS = DATA/"rar_ring_projection_1759026"
FIELD = DATA/"ddo52_fixed_field_1657967"
MESH = DATA/"ddo52_force_grid_1630196"
SCORE = DATA/"ddo52_score_1662465"
REFIT = DATA/"ddo52_hi_refit_1746289"
TRACERS = {"sparc":2, "cb1989":16, "circular":16}


def checked(directory, name, manifest="artifacts.sha256"):
    data = directory/name
    hashes = dict((line.split()[1],line.split()[0])
                  for line in (directory/manifest).read_text().splitlines())
    if sha256(data.read_bytes()).hexdigest()!=hashes[name]:
        raise ValueError("Incorrect input digest for "+str(data))
    return data


def read_csv(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write_rows(name, rows):
    with open(name, "x", newline="") as f:
        out=csv.DictWriter(f, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def vertices(x, err, degree):
    """Extreme weights of sum |w_i| s_i <= 1 subject to sum w_i x_i^j = 0."""
    if not (np.all(np.diff(x)>0) and np.all(err>0) and np.isfinite(x).all()
            and np.isfinite(err).all() and len(x)==len(err) and 0<=degree<=len(x)-2):
        raise ValueError("Invalid radii, uncertainties or degree")
    # Any extreme point has at most degree+2 nonzero components. The
    # divided-difference weights are the unique null direction on that set.
    support = np.array(list(combinations(range(len(x)),degree+2)))
    xsub = x[support]
    dx = xsub[:,:,None]-xsub[:,None,:]+np.eye(degree+2)
    w = np.zeros((len(support),len(x)))
    w[np.arange(len(w))[:,None],support] = 1./np.prod(dx,axis=2)
    w /= (np.abs(w)@err)[:,None]
    np.testing.assert_allclose(np.abs(w)@err,1.,rtol=2e-14)
    np.testing.assert_allclose(w@np.vander(x,degree+1),0,atol=2e-11)
    return w,support


def dual(x, err, u, degree):
    # Independent minimax polynomial fit, in units of the marginal errors.
    design=np.vander(x,degree+1)
    a=np.column_stack((np.vstack((design,-design)),-np.tile(err,2)))
    fit=linprog([0.]*(degree+1)+[1.], A_ub=a, b_ub=np.r_[u,-u],
                bounds=[(None,None)]*(degree+1)+[(0,None)], method="highs",
                options={"primal_feasibility_tolerance":1.e-10,
                         "dual_feasibility_tolerance":1.e-10})
    if not fit.success:
        raise RuntimeError(fit.message)
    return fit.fun


def box(r, baryon, q, masses, n):
    """Enclose every u_i over each cell in the mass and concentration grid."""
    grid=np.geomspace(masses[0],masses[2],n+1)
    offset=np.linspace(-.11,.11,n+1)
    u,frac,r200,c,xx,alpha=nfw(r,baryon,q,grid[:,None,None],offset[None,:,None])
    if not (masses[0]<masses[1]<masses[2] and alpha.min()>=-.11 and
            alpha.max()<0 and np.all(frac>0) and np.all(xx<c)
            and np.all(np.diff(u,axis=0)<0) and np.all(np.diff(u,axis=1)<0)):
        raise ValueError("NFW domain or monotonicity")
    # s(x) = d ln f/d ln x decreases with x and lies in (0,2). Thus
    # d ln Vh^2/d ln c > 0 and d ln Vh^2/d ln M > 1-2/3-.11*2 > 0.
    lo=u[1:,1:].reshape(-1,len(r))-1.e-12
    hi=u[:-1,:-1].reshape(-1,len(r))+1.e-12
    return lo,hi,u


def limits(lo,hi,u,w):
    # Signed values, positive and negative terms bounded separately.
    left, right, sampled_low, sampled_high=[],[],[],[]
    for block in np.array_split(w,max(1,(len(w)+31)//32)):
        pos,neg=np.maximum(block,0).T,np.minimum(block,0).T
        left.extend((lo@pos+hi@neg).min(axis=0))
        right.extend((hi@pos+lo@neg).max(axis=0))
        value=u.reshape(-1,u.shape[-1])@block.T
        sampled_low.extend(value.min(axis=0))
        sampled_high.extend(value.max(axis=0))
    a,b,s,t=map(np.asarray,(left,right,sampled_low,sampled_high))
    if not (np.all(a<=s) and np.all(b>=t)):
        raise AssertionError("Cell envelope missed a sampled contrast")
    return a,b,s,t


def pilots(groups,n):
    summary={}
    bounds=[]
    for tracer,count in TRACERS.items():
        selected=[g for g in groups if g["tracer"]==tracer]
        if not selected or sum(len(g["photometry"]) for g in selected)!=count:
            raise ValueError(tracer)
        first=selected[0]
        r,v,e=(np.asarray(first[k]) for k in ("r_kpc","speed_kms","sigma_kms"))
        s=2*e/(np.log(10)*v)
        x=np.log10(r)
        wp,indices=vertices(x,s,0)
        wq,quad=vertices(x,s,2)
        pair,upper=[],[]
        for g in selected:
            for key in ("r_kpc","speed_kms","sigma_kms"):
                np.testing.assert_array_equal(first[key],g[key])
            b,q=(np.asarray(g[k]) for k in ("baryon_kms2","qumond_kms"))
            for name,cal in g["photometry"].items():
                masses=cal["mass_msun"]
                low,high,u=box(r,b,q,masses,n)
                # Test the finite contrast enumeration against an independent LP.
                for deg,w in ((0,wp),(2,wq)):
                    for signal in (u[0,0],u[-1,-1],nfw(r,b,q,masses[1],0.)[0]):
                        np.testing.assert_allclose(abs(w@signal).max(),dual(x,s,signal,deg),
                                                   atol=2.e-8,rtol=1.e-8)
                pl=limits(low,high,u,wp)
                qa,qb,qs,qt=limits(low,high,u,wq)
                pair.append(pl)
                upper.append([max(-qa.min(),qb.max()),max(-qs.min(),qt.max())])
        a,b,c,d=np.array(pair).transpose(1,0,2)
        # Same pair, orientation, and error vector over all halo and disc settings.
        per_pair=np.maximum(a.min(0),-b.max(0))
        sampled=np.maximum(c.min(0),-d.max(0))
        upper=np.asarray(upper)
        best=int(per_pair.argmax())
        edge=int(np.where((indices[:,0]==0)&(indices[:,1]==len(r)-1))[0][0])
        for k,(i,j) in enumerate(indices):
            bounds.append(dict(resolution=n,tracer=tracer,inner_kpc=r[i],outer_kpc=r[j],
                        signed_min=a[:,k].min(),signed_max=b[:,k].max(),
                        sampled_min=c[:,k].min(),sampled_max=d[:,k].max(),
                        oriented_lower=per_pair[k],selected=int(k==best)))
        summary[tracer]=dict(cases=count,quadruples=len(quad),pairs=len(indices),
            outermost_pair_kpc=r[indices[edge]].tolist(),
            outermost_bound=per_pair[edge],outermost_sample=sampled[edge],
            best_pair_kpc=r[indices[best]].tolist(),best_pair_bound=per_pair[best],
            best_pair_sample=sampled.max(),quad_upper=upper[:,0].max(),quad_sample=upper[:,1].max())
    return summary,bounds

def scale_box(v,e,m):
    """Exact intersection of the intervals for a common multiplier of model speed."""
    if len(v)<2 or np.any(np.minimum(np.minimum(m,e),v)<=0) or not np.isfinite([v,m,e]).all():
        raise ValueError("Nonpositive or missing speed or error")
    a,b=v/m,e/m
    need=(a[:,None]-a[None,:])/(b[:,None]+b[None,:])
    i,j=np.unravel_index(need.argmax(),need.shape)
    t=need[i,j]
    scale=(a-t*b).max()
    np.testing.assert_allclose(scale,(a+t*b).min(),atol=1e-13)
    np.testing.assert_allclose(np.max(abs(v-scale*m)/e),t,atol=1.e-12)
    fit=linprog([0,1],A_ub=np.column_stack((np.r_[m,-m],-np.tile(e,2))),
                b_ub=np.r_[v,-v],method="highs")
    if not fit.success:
        raise ValueError(fit.message)
    np.testing.assert_allclose(fit.fun,t,atol=2.e-10)
    return dict(inflation=t,scale=scale,active_low=int(i),active_high=int(j),
                unscaled=np.max(abs(v-m)/e),ratio=m[-1]/m[0])


def shape(v,s,m):
    y=2*np.log10(v/m)
    z=y-np.average(y,weights=s**-2)
    a=np.diff(np.eye(len(y)),axis=0)
    d=np.linalg.norm(z/s)
    np.testing.assert_allclose(d**2,(a@y)@np.linalg.solve((a*s**2)@a.T,a@y),atol=2.e-11)
    return d


def ddo52():
    score=json.loads(checked(SCORE,"score.json","results.sha256").read_text())
    frozen=(FIELD/"frozen_prediction.json").read_bytes()
    if sha256(frozen).hexdigest()!=score["frozen_sha256"]:
        raise ValueError("Original predictions changed")
    spec=json.loads(frozen)
    radii=np.asarray(spec["primary_arcsec"])
    np.testing.assert_array_equal(radii,[36.,72.,108.])
    v,e=(np.asarray(score[k]) for k in ("circular_speed_km_s","marginal_error_km_s"))
    x=np.log10(radii)
    w=vertices(x,np.ones(3),1)[0][0]
    w/=w[1]
    s=2*e/(v*np.log(10))
    def pick(rows,key="angle_arcsec"):
        cut=sorted([z for z in rows if float(z[key]) in radii],key=lambda z:float(z[key]))
        np.testing.assert_array_equal([float(z[key]) for z in cut],radii)
        return cut
    ref=pick(read_csv(checked(REFIT,"products/comparison.csv")),"radius_arcsec")
    def arr(rows,k):
        return np.array([float(z[k]) for z in rows])
    np.testing.assert_array_equal(arr(ref,"vcirc_published_km_s"),v)
    np.testing.assert_array_equal(arr(ref,"vcirc_published_sigma_km_s"),e)
    refit=np.hypot(arr(ref,"vrot_refit_km_s"),arr(ref,"vadrift_published_km_s"))
    np.testing.assert_allclose(refit,arr(ref,"vcirc_using_published_drift_km_s"),rtol=1.e-14)
    def bend(speed):
        return w@np.log10(speed**2/radii)
    summary=dict(published=v.tolist(),error=e.tolist(),refit=refit.tolist(),
                 ratio_upper=(v[-1]+e[-1])/(v[0]-e[0]),
                 ratio_lower=(v[-1]-e[-1])/(v[0]+e[0]),
                 published_bend=bend(v),refit_bend=bend(refit))
    np.testing.assert_allclose(bend(v),score["observation"]["contrast_dex"],atol=1.e-13)
    models=read_csv(checked(FIELD,"predicted_rings.csv","results.sha256"))
    halos=read_csv(checked(FIELD,"halo_sensitivity.csv","results.sha256"))
    grid=read_csv(checked(MESH,"resolution_rings.csv","results.sha256"))
    sectors=read_csv(checked(FIELD,"primary_azimuthal_sensitivity.csv","results.sha256"))
    rows=[]
    def add(speed,model,key,mesh,region="full_ring",ds=0.,dc=0.):
        rows.append(dict(model=model,map=key,mesh=mesh,region=region,ds=ds,dc=dc,
                v36=speed[0],v72=speed[1],v108=speed[2],bend=bend(speed),
                D_shape=shape(v,s,speed),D_refit_same_weights=shape(refit,s,speed),
                **scale_box(v,e,speed)))
    for key in ("natural","robust"):
        def table(rows,m):
            return pick([z for z in rows if z["weighting"]==key and z["model"]==m])
        r=arr(table(models,"qumond"),"radius_kpc")
        primary={}
        for m in ("qumond","nfw_plus_baryons","newtonian"):
            ring=table(models,m)
            speed=arr(ring,"force_equivalent_km_s")
            np.testing.assert_allclose(speed**2,r*KPC*arr(ring,"g_radial_m_s2")/1.e6,rtol=2.e-14)
            primary[m]=speed
            if m=="newtonian":
                continue
            if key=="natural":
                field="qumond_dex" if m=="qumond" else "halo_dex"
                np.testing.assert_allclose(bend(speed),score["primary"][field],rtol=0,atol=1.e-13)
            for region in ("full_ring","positive_major_axis","negative_major_axis"):
                rec,=[z for z in sectors if z["weighting"]==key and z["model"]==m and z["selection"]==region]
                sector=np.array([float(rec["g_"+k+"_m_s2"]) for k in ("left","centre","right")])
                trial=np.sqrt(sector*r*KPC/1.e6)
                np.testing.assert_allclose(bend(trial),float(rec["contrast_dex"]),atol=1.e-13)
                if region=="full_ring":
                    np.testing.assert_allclose(trial,speed,rtol=1.e-13)
                else:
                    add(trial,m,key,256,region)
        for mesh in (128,256,512):
            temp=[z for z in grid if int(z["mesh"])==mesh]
            curves={}
            for m in primary:
                records=table(temp,m)
                np.testing.assert_allclose(arr(records,"radius_kpc"),r,rtol=1.e-14)
                curves[m]=np.sqrt(arr(records,"g_m_s2")*r*KPC/1.e6)
                if mesh==256:
                    np.testing.assert_allclose(curves[m],primary[m],rtol=5.e-12,atol=0.)
                    curves[m]=primary[m]
            add(curves["qumond"],"qumond",key,mesh)
            for entry in halos:
                if entry["weighting"]!=key:
                    continue
                ds,dc,mass,rv,c=(float(entry[k]) for k in
                    ("stellar_offset_dex","concentration_offset_dex","m200c_msun","r200c_kpc","c200"))
                def f(t):
                    return np.log1p(t)-t/(1+t)
                halo=G*(1-.046/.272)*mass*f(c*r/rv)/(r*f(c))
                speed=np.sqrt(curves["newtonian"]**2+halo)
                if mesh==256:
                    np.testing.assert_allclose(bend(speed),float(entry["primary_contrast_dex"]),atol=1.e-13)
                if ds==dc==0:
                    np.testing.assert_allclose(speed,curves["nfw_plus_baryons"],rtol=1.e-12,atol=0.)
                add(speed,"nfw_plus_baryons",key,mesh,ds=ds,dc=dc)
    if len(rows)!=68:
        raise ValueError("Incomplete DDO 52 sensitivity set")
    for m in ("qumond","nfw_plus_baryons"):
        keep=[z for z in rows if z["region"]=="full_ring" and z["model"]==m]
        nominal,=[z for z in keep if z["map"]=="natural" and z["mesh"]==256 and z["ds"]==z["dc"]==0]
        summary[m]=dict(nominal=nominal,entries=len(keep))
        for k in ("inflation","ratio","D_shape","D_refit_same_weights","bend"):
            vals=[z[k] for z in keep]
            summary[m][k]=[min(vals),max(vals)]
    return summary,rows


def main():
    groups=json.loads(checked(RINGS,"rings.json").read_text())
    final,rows=pilots(groups,128)
    fine,second=pilots(groups,256)
    for key in final:
        for stat in ("best_pair_bound","outermost_bound"):
            if fine[key][stat]<final[key][stat]-1.e-10:
                raise ValueError("Inconsistent nested lower bounds")
        if fine[key]["quad_upper"]>final[key]["quad_upper"]+1.e-10:
            raise ValueError("Inconsistent nested upper bound")
    ddo,observed=ddo52()
    write_rows("pairs.csv",rows+second)
    write_rows("ddo52.csv",observed)
    with open("report.json","x") as f:
        json.dump(dict(coarse=final,fine=fine,ddo52=ddo),f,indent=2,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
