"""Uniform DDO 133 fields at three stellar normalizations, sampled for beam tests."""
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from ddo133_field import (CASES, RADII, R, MESHES, LIGHTS, GASES, KPC, KPC_CM, volume,
                          discrete_reference, UNITS_TIME_S, A0_CGS, write_csv)
from ngc1744_forces import midplane, sample

ML = (.5, .3, .7)
DENSE = np.arange(.5, 251., .5)
NATIVE = np.searchsorted(DENSE, RADII)
TASKS = tuple((ml,n) for ml in ML for n in range(len(CASES)))


def radial(plane, xy, pitch):
    """Bilinear interpolation in physical disc coordinates, ordered as (x,y)."""
    n = plane.shape[1]
    if plane.shape != (2,n,n) or xy.shape[0] != 2 or pitch <= 0:
        raise ValueError("Invalid grid for radial projection")
    pos = xy/pitch+(n-1)*.5
    length = np.hypot(*xy)
    if not (length>0).all() or pos.min()<0 or pos.max()>n-1:
        raise ValueError("Undefined direction or incomplete field")
    gx,gy = [map_coordinates(a, pos, order=1, mode="constant", cval=np.nan) for a in plane]
    return -(gx*xy[0]+gy*xy[1])/length


def ring_grid(angles):
    phi = 2*np.pi*np.arange(angles)/angles
    return np.stack((np.cos(phi),np.sin(phi)))[:,None,:]*(KPC*DENSE[None,:,None])


def measure(stars, gas, mesh, old, key):
    box, cells = MESHES[mesh]
    length = box*KPC_CM
    pitch = box/cells
    keep = int(5./pitch)
    centre = cells//2
    sel = slice(centre-keep,centre+keep)
    density = volume(stars,gas,box,cells)
    newton,qumond = discrete_reference(density,1./cells,A0_CGS*UNITS_TIME_S**2/length)
    del density
    geometry = dict(unit_length_cm=length)
    arrays, errors = {}, {}
    for label,f in (("g",newton),("q",qumond)):
        plane = midplane(f,geometry)[:,sel,sel].copy()
        grid = radial(plane,ring_grid(256),pitch)
        values,_ = sample(f,R,geometry)
        check = grid[NATIVE,::4]
        np.testing.assert_allclose(values[0], check, rtol=1.e-10, atol=1.e-23)
        if old is not None:
            reference = old[key+label][0,0]
            np.testing.assert_allclose(check, reference, rtol=1.e-10, atol=1.e-23)
            errors[label+"_baseline_ms2"] = float(np.max(abs(check-reference)))
        else:
            errors[label+"_baseline_ms2"] = None
        if not (np.isfinite(grid).all() and np.isfinite(plane).all()):
            raise ValueError("Invalid field")
        arrays[key+label+"_plane"] = plane
        arrays[key+label+"_mean"] = np.stack([grid[:,::4].mean(axis=1),grid.mean(axis=1)])
        errors[label+"_angular_ms2"] = np.max(abs(np.diff(arrays[key+label+"_mean"][:,NATIVE], axis=0)))
    return arrays,errors


def run(root, out, task):
    ml,n = TASKS[task]
    origin,pa = CASES[n]
    out.mkdir()
    np.testing.assert_array_equal(DENSE[NATIVE],RADII)
    results = []
    maps = root/"ddo133_maps_1753106/products"/f"{origin}_{pa}.npz"
    benchmark = root/"ddo133_field_1753130"/str(n)/"products/fields.npz"
    stored = dict(radii=DENSE, ml=ml, origin=origin, pa=pa)
    with np.load(maps) as z, np.load(benchmark) as old:
        for light in LIGHTS:
            stars = z[light]*(ml/.5)
            stored[light+"_mass"] = stars.sum()
            for gas in GASES:
                for mesh in MESHES:
                    key = f"{light}_{gas}_{mesh}_"
                    fields,errors = measure(stars,z[gas],mesh,old if ml==.5 else None,key)
                    stored.update(fields)
                    row = dict(origin=origin,pa=pa,ml=ml,light=light,gas=gas,mesh=mesh,
                               stellar_msun=stars.sum(),gas_msun=z[gas].sum(),**errors)
                    results.append(row)
                    print(task,key,flush=True)
    if len(results)!=12:
        raise ValueError("Incomplete set of fields")
    write_csv(out/"checks.csv",results)
    np.savez_compressed(out/"planes.npz",**stored)


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
