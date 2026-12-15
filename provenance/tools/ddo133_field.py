"""Static 3D gravity predictions on matched angular rings in DDO 133."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

from ddo133_maps import CASES, RADII, KPC, GASES, LIGHTS, SIZE, STEP, write_csv
from ddo52_fixed_field import density_reference, KPC_CM, halo_parameters, dm_v2, M_PER_KPC
from ddo52_prepare_disc_map import write_map, UNIT_DENSITY, BOX_KPC
from analyze_qumond_spherical_reference import A0_CGS, MSUN_G, UNITS_TIME_S, discrete_reference
from ngc1744_forces import relative, sample

# Same spatial sampling across box sizes, then a finer grid in the smaller box.
MESHES = {"base": (32, 256), "wide": (64, 512), "fine": (32, 512)}
HEIGHTS = (.30, .20)
R = KPC*RADII
FRAMES = ("raw", "relative")


def volume(stars, gas, box, cells):
    """Sum in-plane masses by exact rebinning and integrate exponentials in z."""
    spacing = box/cells
    n = round(spacing/STEP)
    width = SIZE//n
    if n*STEP != spacing or n*width != SIZE or width>cells or (cells-width)%2 or cells%2:
        raise ValueError("Require aligned cells")
    rows = slice((cells-width)//2, (cells+width)//2)
    mass_unit = UNIT_DENSITY*(spacing*KPC_CM)**3/MSUN_G
    result = np.zeros((cells, cells, cells))
    z = (np.abs(np.arange(cells)+.5-.5*cells)-.5)*spacing
    for grid, h in zip((stars, gas), HEIGHTS, strict=True):
        if grid.shape != (SIZE,SIZE) or np.min(grid)<0 or not np.isfinite(grid).all() or grid.sum()<=0:
            raise ValueError("Invalid surface map")
        xy = grid.reshape(width,n,width,n).sum(axis=(1,3)).T
        fraction = np.exp(-z/h)*(-.5*np.expm1(-spacing/h))
        np.testing.assert_allclose(fraction.sum(), -np.expm1(-.5*box/h), rtol=1.e-12)
        result[rows,rows,:] += (xy/mass_unit)[:,:,None]*fraction
    np.testing.assert_allclose(result.sum()*mass_unit, stars.sum()+gas.sum(), rtol=2.e-12)
    return result


def audit(stars, gas):
    """Check array order, mass units and block averaging against the archived map reader."""
    desc = dict(box_kpc=BOX_KPC, pixels_per_axis=SIZE, step_kpc=STEP,
                unit_density_g_cm3=UNIT_DENSITY, unit_length_cm=BOX_KPC*KPC_CM,
                exponential_heights_kpc=HEIGHTS)
    with TemporaryDirectory(dir=".") as temp:
        path = Path(temp)/"map.gz"
        write_map(path, stars, gas, size=SIZE, pitch=STEP)
        ref = density_reference(path, desc, 256, [stars.sum(),gas.sum()])
    direct = volume(stars, gas, BOX_KPC, 256)
    error = np.max(np.abs(ref-direct))/ref.max()
    np.testing.assert_allclose(ref, direct, atol=ref.max()*1.e-14, rtol=1.e-12)
    return error

def responses(stars, gas, box, cells):
    density = volume(stars, gas, box, cells)
    geom = dict(unit_length_cm=box*KPC_CM)
    fields = discrete_reference(density, 1./cells, A0_CGS*UNITS_TIME_S**2/(box*KPC_CM))
    result = {}
    for name, force in zip(("g","q"), fields, strict=True):
        values, centre = sample(force, R, geom)
        shifted = relative(values,centre)
        np.testing.assert_allclose(values.mean(axis=2), shifted.mean(axis=2),
                                   atol=1.e-24, rtol=1.e-11)
        combined = np.stack([values, shifted])
        if combined.shape != (2,2,15,64) or not np.isfinite(combined).all():
            raise ValueError("Missing or invalid field")
        result[name] = combined
        result[name+"_centre"] = centre
    return result


def curves(key, fields, halo):
    extra = dm_v2(R,*halo)*1.e6/(R*M_PER_KPC)
    for k,frame in enumerate(FRAMES):
        g, q = fields["g"][k,0], fields["q"][k,0]
        h = g+extra[:,None]
        for i,r in enumerate(R):
            row = dict(**key, frame=frame, radius_arcsec=RADII[i], radius_kpc=r)
            for label,arr in (("newton",g),("qumond",q),("nfw",h)):
                profile = arr[i]
                med = np.median(profile)
                row[label+"_mean_ms2"] = np.mean(profile)
                row[label+"_median_ms2"] = med
                row[label+"_inward"] = np.count_nonzero(profile>0)
                row[label+"_median_kms"] = np.sqrt(med*r*M_PER_KPC)/1.e3 if med>0 else None
            yield row

def run(folder, out, index):
    origin, pa = CASES[index]
    out.mkdir()
    records, params, stored = [], [], {}
    with np.load(folder/f"{origin}_{pa}.npz") as z:
        np.testing.assert_array_equal(z["radii_arcsec"], RADII)
        for light in LIGHTS:
            stars = z[light]
            halo = halo_parameters(stars.sum(),0.,0.)
            for reduction in GASES:
                gas = z[reduction]
                error = audit(stars,gas)
                stored[reduction+"_pairs"] = z[reduction+"_pairs"]
                for mesh,(box,cells) in MESHES.items():
                    key = dict(origin=origin, pa_deg=pa, light=light, gas=reduction, mesh=mesh)
                    fields = responses(stars, gas, box, cells)
                    for name, samples in fields.items():
                        stored[f"{light}_{reduction}_{mesh}_{name}"] = samples
                    records.extend(curves(key, fields, halo))
                    params.append(dict(**key, box_kpc=box, cells=cells, step_pc=1000*box/cells,
                                       stellar_msun=stars.sum(), gas_msun=gas.sum(),
                                       m200_msun=halo[0], r200_kpc=halo[1], c200=halo[2],
                                       packing_error_over_peak=error))
                    print(key, flush=True)
    if len(records)!=360 or len(params)!=12:
        raise ValueError("Missing DDO 133 profiles")
    write_csv(out/"parameters.csv",params)
    write_csv(out/"curves.csv",records)
    np.savez_compressed(out/"fields.npz",**stored)


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
