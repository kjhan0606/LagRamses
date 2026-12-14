"""Beam transfer of the alternating velocity bend on three DDO 52 rings."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from ddo52_fixed_field import M_PER_KPC, PRIMARY, REDUCTIONS, RESULTS, sha256
from ddo52_hi_common_beam import beam_covariance
from ngc1744_beam_null import beam_weights


def leakage(response, theta, inc, order):
    """Worst bend per unit Euclidean coefficient norm allowed separately at each radius."""
    basis = [np.sin(inc)*projection*f(order*theta)
             for projection in (np.cos(theta), np.sin(theta)) for f in (np.cos,np.sin)]
    return float(np.linalg.norm(response@np.stack(basis,axis=1),axis=1).sum())


def symmetric_enclosure(response, baryons, p, scale):
    """Pair opposite columns before allowing any common nonnegative acceleration."""
    n = response.shape[1]//2
    np.testing.assert_allclose(response[:,:n], response[:,n:], atol=1e-13, rtol=0)
    np.testing.assert_allclose(p[:n],-p[n:],atol=1e-14,rtol=0)
    floor = np.maximum(0.,-baryons.min(axis=1,keepdims=True))
    speed = scale[:,None]*np.sqrt(baryons+floor)
    terms = response[:,:n]*p[:n]*(speed[:,:n]-speed[:,n:])
    return [float(np.minimum(terms,0.).sum()),float(np.maximum(terms,0.).sum())]


def measure(a, r, b, q, halo, geometry, beam, factor, dipole, cutoff, *, gas_map=None):
    if (factor not in (1,2,4,8) or abs(dipole)>=1 or b.shape!=(len(a),64)
            or q.shape!=b.shape or not np.isfinite([b,q]).all() or halo.shape!=a.shape
            or not np.all(np.isfinite(halo)&(halo>=0))):
        raise ValueError("Invalid force or light grid")
    np.testing.assert_allclose(a,4.5*np.arange(1,len(a)+1))
    np.testing.assert_allclose(r,a*r[0]/a[0])
    inc,pa = np.deg2rad([geometry["inclination_deg"],geometry["pa_deg"]])
    cov = beam_covariance(beam)
    reach = cutoff*np.sqrt(np.linalg.eigvalsh(cov).max())/np.cos(inc)
    if not 0<inc<np.pi/2 or min(PRIMARY)-reach<=a[0] or max(PRIMARY)+reach>=a[-1]:
        raise ValueError("Beam exceeds force support")
    axes = np.array([[np.sin(pa),np.cos(pa)],[np.cos(pa),-np.sin(pa)]])
    def sky(rad,phi):
        unit = np.column_stack([np.cos(phi),np.cos(inc)*np.sin(phi)])
        return (rad[:,None,None]*(unit@axes.T)).reshape(-1,2)
    i = np.arange((len(a)-1)*factor+1)/factor
    j = np.arange(64*factor)/factor
    theta = j*np.pi/32
    radii = a[0]*(1+i)
    flux = radii[:,None]*(1+dipole*np.cos(theta))/(1.2+np.exp(radii[:,None]/77))
    if gas_map is not None:
        from ddo52_continuity import polar_gas
        if dipole!=0:
            raise ValueError("A measured gas map replaces the synthetic dipole")
        radius = radii*r[0]/a[0]
        gas = polar_gas(gas_map,radius,theta)
        flux = gas*radii[:,None]
    targets = sky(np.array(PRIMARY),np.arange(8)*np.pi/4)
    w,good = beam_weights(sky(radii,theta),flux.ravel(),targets,cov,cutoff=cutoff)
    if gas_map is not None and not good.all():
        return dict(status="missing_light",factor=factor,cutoff_sigma=cutoff)
    w.eliminate_zeros()
    if not good.all():
        raise ValueError("Missing aperture")
    # Collapse all 24 normalized beams to the signed functional before
    # bounding the halo or calculating the norm of the harmonic response.
    t = np.log(2)/np.log(3)
    coeff = np.kron([t-1,1.,-t],(-1.)**np.arange(8)/8)
    response = (w.T@coeff).reshape(flux.shape)
    np.testing.assert_allclose(response.sum(),0.,atol=1e-12)
    p = np.sin(inc)*np.cos(theta)
    scale = np.sqrt(radii*r[0]/a[0]*M_PER_KPC)/1000
    def interpolate(g):
        return map_coordinates(np.column_stack([g,g[:,0]]),np.broadcast_arrays(i[:,None],j),
                               order=1,mode="nearest")
    g,h = interpolate(b),interpolate(q)
    total = g+np.interp(radii,a,halo)[:,None]
    active = np.asarray(w.sum(axis=0)).reshape(flux.shape)>0
    row = dict(factor=factor,dipole=dipole,cutoff_sigma=cutoff,
               leakage_per_kms=[leakage(response,theta,inc,m) for m in (1,2,3)])
    for name,field in (("qumond",h),("nfw",total)):
        if np.any(field[active]<=0):
            return dict(row,status="nonpositive_"+name)
        speed = scale[:,None]*np.sqrt(np.where(active,field,0.))
        values = w@(speed*p).ravel()
        row[name+"_centroids_kms"] = values.tolist()
        row[name+"_bend_kms"] = float(coeff@values)
    row["gap_kms"] = row["qumond_bend_kms"]-row["nfw_bend_kms"]
    from ddo52_octant_flow import streaming
    target = np.subtract(row["qumond_centroids_kms"],row["nfw_centroids_kms"])
    row["streaming"] = streaming(w,radii,theta,inc,PRIMARY,target)
    if gas_map is not None:
        from ddo52_continuity import measure_flow
        row.pop("dipole")
        circular = scale[:,None]*np.sqrt(np.where(total>0,total,np.nan))
        row["continuity"] = measure_flow(radius,theta,gas,circular,
            np.asarray(PRIMARY)*r[0]/a[0],inc,w,coeff,target,
            qumond=scale[:,None]*np.sqrt(np.where(h>0,h,np.nan)))
    elif dipole==0:
        # Only illuminated points constrain the halo floor.
        lo,hi = symmetric_enclosure(response,np.where(active,g,0.),p,scale)
        if not lo-1e-10 <= row["nfw_bend_kms"] <= hi+1e-10:
            raise ValueError("Nominal halo outside enclosure")
        row["qumond_minus_halo_kms"] = [row["qumond_bend_kms"]-hi,row["qumond_bend_kms"]-lo]
    return dict(row,status="ok")


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--continuity",action="store_true")
    args = cli.parse_args()
    root = RESULTS/"ddo52_outer_1746240/products"
    files = [root/"forces.npz",root/"profiles.csv",RESULTS/"ddo52_disc_map_20261203/sources.json",
             RESULTS/"ddo52_hi_refit_1746289/products/cube_input.json"]
    if list(map(sha256,files)) != [
            "56b4f10707359d82dd2486e389eedad18c9c1498ea203ef31d093d6024af595d",
            "5e05f9b28b03443afec80002078db76e9f58b49faf477c6c89ccbc0b58c1fd87",
            "4448b21eb6ec6d64d303de2665a2becd2cfad578ce4f4dd77ef47059bb566857",
            "5e6ba8ce43d50ec5607224577f9da1230ec4849c4000560f5066183828a1d86b"]:
        raise ValueError("Unexpected input")
    geom = json.loads(files[2].read_text())["geometry"]
    beam = json.loads(files[3].read_text())
    with files[1].open() as f:
        profiles = list(csv.DictReader(f))
    rows = []
    with np.load(files[0]) as data:
        np.testing.assert_allclose(data["azimuth_rad"],np.arange(64)*np.pi/32)
        a,r = data["angle_arcsec"],data["radius_kpc"]
        for w in REDUCTIONS:
            def profile(model):
                use = [x for x in profiles if x["model"]==model and x["weighting"]==w]
                np.testing.assert_array_equal([float(x["angle_arcsec"]) for x in use],a)
                return np.array([float(x["g_radial_m_s2"]) for x in use])
            halo = profile("nfw_plus_baryons")-profile("newtonian")
            gas_map = None
            if args.continuity:
                path = files[2].parent/(w+"_disc_map_code.dat.gz")
                hashes = dict(natural="f7c0c7147c16720c71aebd694195562293bc3380321ac634792ea053e369247b",
                              robust="4db69972d9dcdac1fa127f60dc1a182c1b9c9d676c80ed87322b8ee482de8b30")
                if sha256(path)!=hashes[w]:
                    raise ValueError("Unexpected prepared map")
                gas_map = np.loadtxt(path,skiprows=2,usecols=1).reshape(256,256)
            for factor in (1,2,4,8):
                for dipole in ((0.,) if args.continuity else (0.,-.2,.2)):
                    for cutoff in (3.,3.5):
                        result = measure(a,r,data[w+"_newtonian_inward_m_s2"],data[w+"_qumond_inward_m_s2"],
                                         halo,geom,beam,factor,dipole,cutoff,gas_map=gas_map)
                        rows.append(dict(weighting=w,**result))
    with Path("continuity.json" if args.continuity else "octant_beam.json").open("x") as f:
        json.dump(rows,f,indent=2,allow_nan=False)


if __name__=="__main__":
    main()
