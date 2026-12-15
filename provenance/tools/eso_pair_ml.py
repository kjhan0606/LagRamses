"""Can any constant stellar normalization rescue the opposite-ray test?"""
import csv
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from analyze_qumond_spherical_reference import fourth_order_force, periodic_poisson
from ddo52_fixed_field import density_reference, write_csv
from eso_pair_sources import CONFIGS, RADII, RAYS, TARGETS
from ngc1744_source import deposit, write_map, UNIT_DENSITY, UNIT_LENGTH_CM, BOX_KPC, PITCH, SIZE
from ngc1744_forces import sample, relative


def interval(gas, stars, tol, lo=0., hi=1.):
    """Closed relaxation in t=Upsilon/(0.5+Upsilon), including both pure endpoints."""
    a,b = np.asarray(gas),np.asarray(stars)
    if a.shape != b.shape or a.shape[-2]!=2 or not np.isfinite([a,b]).all():
        raise ValueError("Expected finite opposite pairs")
    factor = 10**tol
    # Both individual forces and both ratio bounds must be nonnegative.
    def margins(m):
        return np.stack((m,factor*m-np.flip(m,axis=-2)))
    y0,y1 = margins(a),margins(b)
    slope = y1-y0
    if np.any((slope==0)&(y0<0)):
        return None
    pos,neg = slope>0,slope<0
    lo = np.max(-y0[pos]/slope[pos],initial=lo)
    hi = np.min(-y0[neg]/slope[neg],initial=hi)
    if lo>hi:
        return None
    return float(lo),float(hi)

def component(xy,mass,stars,mesh,scale,radii):
    pixels = deposit(*xy,mass)
    empty = np.zeros_like(pixels)
    maps = (pixels,empty) if stars else (empty,pixels)
    source = dict(box_kpc=BOX_KPC,pixels_per_axis=SIZE,step_kpc=PITCH,unit_density_g_cm3=UNIT_DENSITY,
                  unit_length_cm=UNIT_LENGTH_CM,exponential_heights_kpc=[.30,.20])
    geometry = dict(unit_length_cm=UNIT_LENGTH_CM*scale)
    with TemporaryDirectory(dir=".") as tmp:
        packed = Path(tmp)/"source.dat.gz"
        write_map(packed,*maps,size=SIZE,pitch=PITCH)
        density = density_reference(packed,source,mesh,[m.sum() for m in maps],box_scale=scale)
    force = fourth_order_force(periodic_poisson(density,1/mesh),1/mesh)
    pair,centre = sample(force,radii,geometry)
    return np.stack([pair[0],relative(pair,centre)[0]])[:,:,RAYS]

def lower_bound(g,s,lo,hi):
    """Minimum achievable worst discrepancy in dex after relaxing strict positivity."""
    def feasible(d):
        return interval(g,s,d,lo,hi) is not None
    if feasible(0.):
        return 0.
    if not feasible(12.):
        return None
    a,b = 0.,12.
    for _ in range(48):
        mid = (a+b)/2
        if feasible(mid):
            b = mid
        else:
            a = mid
    return a


def limits(g,s,ok):
    for k in range(9):
        idx = np.arange(k,k+5,2)
        a,b = g[:,:,idx],s[:,:,idx]
        covered = bool(ok[:,idx].all())
        best = lower_bound(a,b,0.,1.)
        restricted = lower_bound(a,b,.3/.8,.7/1.2)
        fields = dict(middle_arcsec=int(RADII[k+2]),covered=covered,
                      relaxed_min_dex=best,relaxed_03_to_07_dex=restricted)
        for tol,name in ((.03,"003"),(.05,"005")):
            result = interval(a,b,tol)
            fields["allowed_"+name] = result is not None
            fields["lower_t_"+name],fields["upper_t_"+name] = result or (None,None)
        yield fields


def check_superposition(g,s,reference):
    reconstructed = g+s
    if len(reference)!=18:
        raise ValueError("Missing combined-source benchmark")
    for rec in reference:
        frame = {"raw":0,"relative":1}[rec["frame"]]
        center, = np.flatnonzero(RADII==int(rec["middle_arcsec"]))
        v = reconstructed[frame,center+np.array([-2,0,2])]
        if bool(np.all(v>0))!=(rec["positive"]=="True"):
            raise ArithmeticError("Positivity changed under superposition")
        if np.all(v>0):
            mismatch = np.max(abs(np.log10(v[:,0,:]/v[:,1,:])))
            np.testing.assert_allclose(mismatch,float(rec["mismatch_dex"]),atol=1e-10,rtol=1e-10)


def run(root,out,mesh,scale,*,targets=TARGETS,reference=None):
    if reference is None:
        reference = Path(__file__).resolve().parents[1]/"results/eso_pair_forces_1751856/products/contrasts.csv"
    with reference.open() as stream:
        checks = list(csv.DictReader(stream))
    out.mkdir()
    if (mesh,scale) not in ((256,1),(512,1),(512,2)):
        raise ValueError("Unsupported grid")
    report,fields = [],{}
    for label,(_,_,_,_,d) in targets.items():
        radii = RADII*(d*1000*np.deg2rad(1/3600))
        for origin in (("kin","p3") if mesh==256 else ("p3",)):
            sources = []
            for cfg in CONFIGS:
                with np.load(root/f"{label}_{cfg}_{origin}.npz") as z:
                    if not sources:
                        xy,mass = z["stars_xy"],z["stars_msun"]
                        stars = component(xy,mass,True,mesh,scale,radii)
                    else:
                        np.testing.assert_array_equal(xy,z["stars_xy"])
                        np.testing.assert_array_equal(mass,z["stars_msun"])
                    gas = component(z["gas_xy"],z["gas_msun"],False,mesh,scale,radii)
                    mask = z["paired"]
                if mesh==256:
                    check_superposition(gas,stars,[r for r in checks if
                        (r["galaxy"],r["origin"],r["map"])==(label,origin,cfg)])
                sources.append((gas,stars,mask))
                for tag,arr in zip(("gas","stars","paired"),sources[-1],strict=True):
                    fields[f"{label}_{origin}_{cfg}_{tag}"] = arr
                print(label,origin,cfg,flush=True)
            for i,key in enumerate((*CONFIGS,"both")):
                data = sources if key=="both" else [sources[i]]
                for row in limits(*(np.stack(arrays) for arrays in zip(*data,strict=True))):
                    report.append(dict(galaxy=label,origin=origin,map=key,mesh=mesh,
                                       box_kpc=BOX_KPC*scale,**row))
    write_csv(out/"limits.csv",report)
    np.savez_compressed(out/"components.npz",**fields)


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]))
