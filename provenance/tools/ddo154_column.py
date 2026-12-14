"""Radial force moments for the same gas column as the vertical virial test."""
import numpy as np

from ngc2403_external_halo import dm_v2
from ngc2403_fr02_periodic_boxes import reflect


def radial_v2(phi, r, z, cell, unit):
    """Return R dPhi/dR averaged in azimuth, plus the archived midplane median."""
    n = len(phi)
    if (phi.shape != (n,n,n) or not np.isfinite(np.r_[r,z,cell,unit]).all()
            or min(cell, unit, min(r)) <= 0 or min(z) < 0 or max(max(r),max(z)) >= (n-3)*cell):
        raise ValueError("Invalid radial column")
    az = 2*np.pi*np.arange(64)/64
    x,y = [r[:,None]*f(az)/cell-.5 for f in (np.cos,np.sin)]
    i,j = np.floor(x).astype(int), np.floor(y).astype(int)
    u = z/cell-.5
    k = np.floor(u).astype(int)
    nodes = np.arange(k.max()+2)
    force = np.zeros((*x.shape,len(nodes)))
    for a,wx in enumerate((1-(x-i),x-i)):
        for b,wy in enumerate((1-(y-j),y-j)):
            for dx,dy,proj in ((1,0,np.cos(az)),(0,1,np.sin(az))):
                def value(step):
                    return phi[reflect(i+a+step*dx,n)[:,:,None],reflect(j+b+step*dy,n)[:,:,None],nodes]
                grad = 8*(value(1)-value(-1))-(value(2)-value(-2))
                force += (proj*wx*wy)[:,:,None]*grad
    force *= r[:,None,None]*unit**2/(12*cell)
    mean = force.mean(axis=1)
    samples = mean[:,reflect(k,n)]*(1-(u-k))+mean[:,k+1]*(u-k)
    return np.median(force[:,:,0],axis=1), mean[:,0], samples


def halo_v2(r,z,halo):
    s = np.hypot(r[:,None],z)
    return dm_v2(s,halo["dmo_m200c_msun"],halo["r200c_kpc"],halo["c200c"])*(r[:,None]/s)**2


def speeds(fields,z,weights,h):
    median,mean,samples = fields
    w = weights/z
    result = dict(midplane_median=median,midplane_mean=mean)
    for limit in (12,16):
        keep = z < limit*h
        np.testing.assert_allclose(w[keep].sum(),-np.expm1(-limit),rtol=1.e-10)
        result[f"column_{limit}h"] = np.average(samples[:,keep],axis=1,weights=w[keep])
    if not np.isfinite(list(result.values())).all() or np.min(list(result.values())) <= 0:
        raise ValueError("Nonpositive integrated radial force")
    return {name:np.sqrt(v2) for name,v2 in result.items()}


def distances(v,obs):
    gap = 2*np.log10(np.asarray(obs["speed_kms"])/v)
    out = {}
    for label,cov in obs["cov_dex2"].items():
        a = np.linalg.solve(cov,np.ones_like(v))
        d = gap-(a@gap)/a.sum()
        out[label] = float(np.linalg.norm(np.linalg.solve(np.linalg.cholesky(cov),d)))
    return out


def compare(fields,r,z,weights,h,anchors,archive,obs):
    baryon,qumond = fields
    models = {"qumond":speeds(qumond,z,weights,h)}
    for name,group in anchors.items():
        halo, = [c for c in group if c["stellar_offset_dex"] == c["concentration_offset_dex"] == 0]
        dm = halo_v2(r,np.r_[0.,z],halo)
        models[name] = speeds((baryon[0]+dm[:,0],baryon[1]+dm[:,0],baryon[2]+dm[:,1:]),z,weights,h)
    result = {}
    for name,variants in models.items():
        result[name] = {}
        for variant,v in variants.items():
            score = {key:distances(v,obs[key]) for key in ("circular","rotation_fixed_cov")}
            if variant == "midplane_median":
                for key,rows in score.items():
                    for label,d in rows.items():
                        for anchor in (anchors if name=="qumond" else [name]):
                            ref = archive["scores"][key][anchor][label]["free_scale"]
                            target = ref["qumond" if name=="qumond" else "nominal_nfw"]
                            np.testing.assert_allclose(d,target,rtol=1.e-8,atol=1.e-9)
            result[name][variant] = dict(speed_kms=v.tolist(),shape_distance=score)
    return result
