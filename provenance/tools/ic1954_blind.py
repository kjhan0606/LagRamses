"""Predict the IC 1954 fixed-window bend from intensity data."""
import argparse
import hashlib
from itertools import product
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
import numpy as np

from ddo52_fixed_field import (A0_CGS, M_PER_KPC, UNITS_TIME_S, dc14_dm_v2,
                               density_reference, discrete_reference, dm_v2,
                               halo_parameters, write_csv)
from eso444_mhongoose_hi import HI_MASS_PER_FLUX, load_maps, read_image
from eso_pair_sources import RAYS, axes, balanced, positions, stars
from mhongoose_dr3_photometry import source_at_centres
from mhongoose_dr3_screen import open_registered_images
from ngc1744_forces import relative, sample
from ngc1744_source import BOX_KPC, PITCH, SIZE, UNIT_DENSITY, UNIT_LENGTH_CM, deposit, write_map
from ddo154_hi_force import HELIUM_FACTOR
from rar_wallaby_mom0_geometry import PHI, RADII, ray_support, read

ALPHA21 = 4.35 / 0.65
MESH_CO_CASES = ((256, 1.), (512, 1.), (512, .5), (512, 2.), (512, 0.))
SPATIAL_CASES = ((512, 1.), (768, 1.), (768, 1.5))


def mass_weights(xy, flux):
    radius = np.linalg.norm(xy, axis=0)
    edges = np.arange(0, 16 * (int(radius.max() / 16) + 2), 16.)
    mass, _ = balanced(radius, flux, edges)
    return mass


def read_co(path, centre, kpc_arcsec):
    image, header = read_image(path)
    if header["OBJECT"].strip() != "IC1954" or header["BUNIT"].strip() != "K km s-1":
        raise ValueError("Unexpected CO source or brightness units")
    wcs = WCS(header).celestial
    y, x = np.nonzero(np.isfinite(image) & (image != 0))
    sky = wcs.pixel_to_world(x, y)
    nearest = float(sky.separation(centre).arcsec.min())
    if nearest > 3600 * header["BMAJ"]:
        raise ValueError("No detected CO near the stellar centre")
    area_pc2 = abs(np.linalg.det(wcs.pixel_scale_matrix)) * (3600 * kpc_arcsec * 1000)**2
    return sky, ALPHA21 * area_pc2 * image[y, x].astype(float)


def coefficients(x):
    fraction = (x[1] - x[0]) / (x[2] - x[0])
    return np.array([fraction - 1, 1., -fraction])


def record(key, model, radial, radii, index, offsets=(0., 0.)):
    rays = radial[:, RAYS[:, index]]
    mean = rays.mean(axis=(1, 2))
    if not np.isfinite(rays).all():
        raise ValueError(f"Nonfinite sampled acceleration for {model}, {key}")
    speed = [float(np.sqrt(g * r * M_PER_KPC) / 1000) if g > 0 else None
             for g, r in zip(mean, radii)]
    log_weights = coefficients(np.log10(radii))
    even = rays.mean(axis=1)
    pair_bends, odd_bends = {}, {}
    for i, g, pair in zip(index, even.T, np.moveaxis(rays, 2, 0)):
        pair_bends[f"bend_pair_{i}_dex"] = float(log_weights @ np.log10(g)) if (g > 0).all() else None
        odd_bends[f"odd_bend_pair_{i}_dex"] = (float(log_weights @ (np.log10(pair[:, 0]) -
                                                                  np.log10(pair[:, 1])))
                                              if (pair > 0).all() else None)
    return dict(**key, model=model, stellar_relation_offset_dex=offsets[0],
                concentration_offset_dex=offsets[1],
                outward_samples=int(np.count_nonzero(rays <= 0)),
                min_sample_ms2=float(rays.min()),
                bend_kms=float(coefficients(radii) @ speed) if None not in speed else None,
                bend_dex=float(log_weights @ np.log10(mean)) if (mean > 0).all() else None,
                **{f"speed_{int(a)}_kms": v for a, v in zip(RADII, speed)},
                **pair_bends, **odd_bends)


def force_fields(path, mesh, masses, radii, box_scale, frame=None, plane=None):
    source = dict(box_kpc=BOX_KPC, pixels_per_axis=SIZE, step_kpc=PITCH,
                  unit_density_g_cm3=UNIT_DENSITY, unit_length_cm=UNIT_LENGTH_CM,
                  exponential_heights_kpc=[.30, .20])
    geometry = dict(unit_length_cm=UNIT_LENGTH_CM * box_scale)
    density = density_reference(path, source, mesh, masses, box_scale=box_scale)
    fields = discrete_reference(density, 1 / mesh,
                                A0_CGS * UNITS_TIME_S**2 / geometry["unit_length_cm"])
    if plane is not None:
        from ngc1744_forces import midplane
        np.save(plane, np.stack([midplane(field, geometry) for field in fields]), allow_pickle=False)
    if frame is not None:
        # The first column of the packed map is stellar. Restrict the
        # vertical profiles to that component in the same mass integrator.
        stellar=density_reference(path, dict(source,exponential_heights_kpc=[.30]),
                                  mesh,masses,box_scale=box_scale)
        factor=geometry["unit_length_cm"]/(100*UNITS_TIME_S**2)
        assert stellar.min()>=0 and (density>=stellar).all()
        for model,field in zip(("newton","qumond"),fields,strict=True):
            def average(weight):
                return np.einsum("ijkl,jkl->i",field[:2],weight)*factor/weight.sum()
            star=average(stellar)
            total=average(density)
            gas=average(density-stellar)
            np.testing.assert_allclose((star*masses[0]+gas*masses[1])/sum(masses),total,atol=1e-21,rtol=1e-9)
            if model=="newton":
                np.testing.assert_allclose(total,0,atol=1e-21)
            frame[model]=(star,total,gas)
    return tuple(sample(field, radii, geometry) for field in fields)


def diagnostic_rows(key, model, angles, field, centre):
    adjusted = relative(field, centre)
    for ring, radius in enumerate(RADII):
        for pair in angles:
            for sign, azimuth in zip(("+", "-"), RAYS[:, pair], strict=True):
                yield dict(**key, model=model, radius_arcsec=int(radius), pair=int(pair), side=sign,
                           raw_inward_ms2=float(field[0, ring, azimuth]),
                           relative_inward_ms2=float(adjusted[0, ring, azimuth]),
                           centre_x_ms2=float(centre[0]), centre_y_ms2=float(centre[1]))


def save_case(directory, number, key, tables):
    """Publish a complete case atomically, outside the final prediction set."""
    directory.mkdir(exist_ok=True)
    dest=directory/f"case_{number:03d}"
    with TemporaryDirectory(dir=directory) as tmp:
        stage=Path(tmp)/"stage"
        stage.mkdir()
        (stage/"key.json").write_text(json.dumps(key,sort_keys=True,allow_nan=False)+"\n")
        for name, rows in tables.items():
            if not rows or any(any(row[k]!=v for k,v in key.items()) for row in rows):
                raise ValueError(f"Incomplete or mixed case in {name}")
            write_csv(stage/name,rows)
        manifest="".join(f"{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.name}\n"
                         for f in sorted(stage.iterdir()))
        (stage/"case.sha256").write_text(manifest)
        stage.rename(dest)


def run(root, inputs, parent, co_file, out, spatial, extension=False, stellar_frame=False, planes=False):
    result, = json.loads(parent.read_text())
    target, = (r for r in read(inputs / "targets.csv") if r["id"] == "J0331-51")
    photo, = (r for r in read(inputs / "photometry.csv") if r["object"] == "IC1954")
    distance = float(target["distance_mpc"])
    scale = distance * 1000 * u.arcsec.to(u.rad)
    radii = RADII * scale
    survey = SkyCoord(target["ra"], target["dec"], unit=(u.hourangle, u.deg))
    centre, light, star_mass, _ = stars(root / "dr3_s4g", photo, distance, restore_edges=True)
    folder = root / "dr3_r00" / target["id"]
    manifest = {r["fits_name"]: r for r in read(inputs / "ic1954_r00.csv")}
    image, labels, beam, header, wcs = open_registered_images(folder, manifest, "r00_t00")
    positive = np.isfinite(image) & (image > 0) & np.isfinite(beam) & (beam > 0)
    label, _ = source_at_centres(labels, positive, wcs, (survey, centre), header["BMAJ"] * 3600)
    support = (labels == label) & positive
    hi_sky, hi_flux, _ = load_maps(folder, "r00_t00", distance_mpc=distance, source_label=label)
    hi_flux *= HELIUM_FACTOR * HI_MASS_PER_FLUX * distance**2
    co_sky, co_mass = read_co(co_file, centre, scale)
    centres = {"survey": survey, "s4g": centre}
    geometries = result["geometries"]
    masks = [ray_support(support, wcs, origin, g["q"] + dq, g["pa_deg"] + dp).all(axis=0)
             for origin, g, dq, dp in product(centres.values(), geometries.values(),
                                              (-.05, 0., .05), (-5., 0., 5.))]
    common = np.logical_and.reduce(masks)
    common &= common[::-1]
    if common.sum() < 7 or not common[5]:
        raise ValueError("Lost pre-existing common coverage")
    index = np.flatnonzero(common)
    rows, matched, diagnostics = [], [], []
    extra_rows = []
    frames = []
    if extension:
        # Exploratory radial sampling, separate from the registered three-ring result.
        angular = np.arange(40., 137., 16.)
        anchors = np.array([0, 2, 4])
        np.testing.assert_array_equal(angular[anchors], RADII)
        covered = np.logical_and.reduce([
            ray_support(support, wcs, origin, g["q"] + dq, g["pa_deg"] + dp, radii=angular)
            for origin, g, dq, dp in product(centres.values(), geometries.values(),
                                             (-.05, 0., .05), (-5., 0., 5.))])
        covered &= covered[:, ::-1].copy()
        np.testing.assert_array_equal(covered[anchors].all(axis=0), common)
        print("Symmetric opposing pairs", covered.sum(axis=1), "major axis", covered[:, 5], flush=True)
        print("40,72,104,136", covered[::2].all(axis=0), "all seven", covered.all(axis=0), flush=True)

    setups = ([(mesh, 1., box) for mesh, box in SPATIAL_CASES] if spatial
              else [(mesh, alpha, 1.) for mesh, alpha in MESH_CO_CASES])
    if spatial and extension:
        # Fixed transfer test with a finer mesh and a larger box at 125 pc.
        setups = [(768,alpha,box) for alpha in (1.,.5,2.) for box in (1.,1.5)]
    if planes:
        assert extension and not spatial and not stellar_frame
        setups = [(n, 1., 1.) for n in (256, 512)]
        (out / "maps").mkdir(parents=True)
    else:
        out.mkdir()
    completed=0
    for (name, origin), (geometry, g) in product(centres.items(), geometries.items()):
        rot = axes(np.rad2deg(np.arccos(g["q"])), g["pa_deg"])
        stellar_grid = deposit(*(positions(light, origin, rot) * scale), star_mass)
        hxy, cxy = (positions(sky, origin, rot) for sky in (hi_sky, co_sky))
        hi_grid = deposit(*(hxy * scale), mass_weights(hxy, hi_flux))
        co_grid = deposit(*(cxy * scale), mass_weights(cxy, co_mass))
        if planes:
            # Use the observed positive H I intensity as a spatial tracer only.
            y, x = np.nonzero(support)
            tracer = positions(wcs.pixel_to_world(x, y), origin, rot)
            np.savez(out / "maps" / f"{name}_{geometry}.npz", xy_arcsec=tracer,
                     intensity=image[y, x], rotation=rot, scale=scale,
                     beam=np.array([header["BMAJ"]*3600, header["BMIN"]*3600, header["BPA"]]))
        for mesh, alpha, box in setups:
            partial={"predictions.csv":rows,"matching.csv":matched}
            if spatial:
                partial["signed_forces.csv"]=diagnostics
            if extension:
                partial["radial_samples.csv"]=extra_rows
            if stellar_frame:
                partial["frames.csv"]=frames
            starts={k:len(v) for k,v in partial.items()}
            gas = hi_grid + alpha * co_grid
            key = dict(origin=name, geometry=geometry, mesh=mesh, co_factor=alpha)
            if spatial:
                key.update(box_kpc=BOX_KPC * box, cell_kpc=BOX_KPC * box / mesh)
            with TemporaryDirectory(dir=out) as scratch:
                packed = Path(scratch) / "disc.dat.gz"
                write_map(packed, stellar_grid, gas, size=SIZE, pitch=PITCH)
                frame={} if stellar_frame else None
                samples = force_fields(packed, mesh, (star_mass.sum(), gas.sum()),
                                       angular * scale if extension else radii, box, frame,
                                       out/"maps"/f"{name}_{geometry}_{mesh}.npy" if planes else None)
            if stellar_frame:
                for model,(field,centre_force) in zip(("newton","qumond"),samples,strict=True):
                    for label,vec in zip(("origin","stellar","total","gas","raw"),
                                         (centre_force,*frame[model],np.zeros(2)),strict=True):
                        acc=relative(field,vec)[0]
                        for j in index:
                            a,b=acc[:,RAYS[:,j]].T
                            inp=(a>0)&(b>0)
                            within_005=np.where(inp,abs(a-b)<=np.tanh(np.log(10)*.05/2)*(a+b),False)
                            frames.append(dict(**key,model=model,frame=label,pair=int(j),
                                ax=vec[0],ay=vec[1],outward=int((a<=0).sum()+(b<=0).sum()),
                                match_005=int(within_005.all()),match_003=int((inp&(abs(a-b)<=
                                np.tanh(np.log(10)*.03/2)*(a+b))).all())))
                write_csv(out / "frames.tmp",frames)
                (out / "frames.tmp").replace(out / "frames.csv")
            if extension:
                for model, (field, centre_force) in zip(("newton", "qumond"), samples, strict=True):
                    adjusted = relative(field, centre_force)[0]
                    assert np.isfinite(adjusted).all()
                    for ring, radius in enumerate(angular):
                        for pair in range(len(PHI)):
                            rays = RAYS[:, pair]
                            pair_mean = adjusted[ring, rays].mean()
                            np.testing.assert_allclose(pair_mean, field[0, ring, rays].mean(),
                                                       rtol=1e-11, atol=1e-24)
                            extra_rows.append(dict(**key, model=model, radius_arcsec=int(radius),
                                radius_kpc=float(radius * scale), pair=pair, covered=int(covered[ring, pair]),
                                plus_ms2=float(adjusted[ring, rays[0]]), minus_ms2=float(adjusted[ring, rays[1]])))
                samples = tuple((field[:, anchors, :], acc) for field, acc in samples)
            newton, qumond = (relative(*sampled)[0] for sampled in samples)
            if spatial:
                for model, (field, centre_force) in zip(("newton", "qumond"), samples, strict=True):
                    diagnostics.extend(diagnostic_rows(key, model, index, field, centre_force))
            for model, field in (("newton", newton), ("qumond", qumond)):
                rows.append(record(key, model, field, radii, index))
            for ds, dc in product((-.15, 0., .15), (-.11, 0., .11)):
                halo = halo_parameters(star_mass.sum(), ds, dc)
                to_accel = 1e6 / (radii * M_PER_KPC)
                nfw = newton + (dm_v2(radii, *halo) * to_accel)[:, None]
                rows.append(record(key, "nfw", nfw, radii, index, (ds, dc)))
                response, meta = dc14_dm_v2(radii, star_mass.sum(), *halo)
                virial = meta["dc14_r92p8c_kpc"]
                if radii.min() > .01 * virial and radii.max() < virial:
                    core = newton + (response * to_accel)[:, None]
                    rows.append(record(key, "dc14", core, radii, index, (ds, dc)))
            for i, pair in zip(index, np.moveaxis(newton[:, RAYS[:, index]], 2, 0)):
                inward = bool((pair > 0).all())
                dex = float(abs(np.log10(pair[:, 0]) - np.log10(pair[:, 1])).max()) if inward else None
                matched.append(dict(**key, pair=int(i), azimuth_deg=float(np.rad2deg(PHI[i])),
                                    inward_at_all_samples=inward, max_baryon_mismatch_dex=dex,
                                    pass_003=inward and dex <= .03, pass_005=inward and dex <= .05))
            completed+=1
            if (spatial and extension) or stellar_frame:
                save_case(out.with_name(out.name+"_cases"),completed,key,
                          {k:v[starts[k]:] for k,v in partial.items()})
            print(key, flush=True)
    assert completed==len(centres)*len(geometries)*len(setups)
    if extension:
        write_csv(out / "radial_samples.csv", extra_rows)
    write_csv(out / "predictions.csv", rows)
    write_csv(out / "matching.csv", matched)
    if spatial:
        write_csv(out / "signed_forces.csv", diagnostics)
    meta = dict(radii_arcsec=RADII.tolist(), radii_kpc=radii.tolist(),
                shared_azimuth_deg=np.rad2deg(PHI[index]).tolist(),
                hi_plus_helium_msun=float(hi_flux.sum()), molecular_msun=float(co_mass.sum()),
                stellar_msun=float(star_mass.sum()), box_kpc=BOX_KPC)
    (out / "report.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for operand in ("root", "inputs", "parent", "co_file", "out"):
        parser.add_argument(operand, type=Path)
    parser.add_argument("--stellar-frame",action="store_true")
    parser.add_argument("--spatial", action="store_true")
    parser.add_argument("--extension", action="store_true")
    parser.add_argument("--planes", action="store_true")
    run(**vars(parser.parse_args()))
