"""Measure spatial overlap for compact H I sources at fixed catalogue positions."""
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u

from rar_paper2_wallaby_hi_radial import design, offsets, read, read_maps, write


def profile(data, ra, dec):
    # Integrate a unit-peak Gaussian restoring beam over each native pixel.
    yy, xx = np.indices(data["image"].shape)
    angle = np.deg2rad(data["beam_pa"])
    ans = np.zeros_like(xx, dtype=float)
    for dx in (-1/3, 0, 1/3):
        for dy in (-1/3, 0, 1/3):
            e, n = offsets(data["wcs"], xx+dx, yy+dy, ra, dec)
            a = (e*np.sin(angle)+n*np.cos(angle))/data["beam_major"]
            b = (e*np.cos(angle)-n*np.sin(angle))/data["beam_minor"]
            ans += np.exp(-4*np.log(2)*(a*a+b*b))/9
    full = data["beam_area"]/data["pixel_area"]
    fraction = ans[data["valid"]].sum()/full
    assert 0 < fraction < 1.001 and abs(ans.sum()/full-1) < .005
    return ans[data["valid"]], fraction


def main():
    targets = {"WALLABY J124433-021916":"1966095", "WALLABY J124531-003203":"1995720"}
    base = Path("/gpfs/kjhan/RAR_QUMOND/analysis")
    moms, counts = [{v["name"]:v for v in read(Path(p))} for p in ("moment.csv","counts.csv")]
    rows = []
    for source in read(Path("map_audit.csv")):
        name = source["name"]
        if name not in targets:
            continue
        d = read_maps(source, moms, counts, base/"rar_p2_wallaby_maps_1768714/maps",
                      base/"rar_p2_wallaby_chancount_1768961/channel_count")
        objects = [o for o in read(Path("crossmatch.csv")) if o["name"]==name]
        objects.sort(key=lambda o:o["oid"]!=targets[name])
        assert objects[0]["oid"]==targets[name] and len(objects) in (2,3)
        coords = SkyCoord([float(o["ra"]) for o in objects],[float(o["dec"]) for o in objects],unit="deg")
        templates, coverage = zip(*(profile(d,c.ra.deg,c.dec.deg) for c in coords))
        # Relative diagonal weights from channel counts. No estimate of significance.
        weight = 1/np.sqrt(d["count"][d["valid"]])
        cols = np.stack(templates,axis=1)*weight[:,None]
        cols /= np.linalg.norm(cols,axis=0)
        geometries = [g for g in read(Path("geometry_fits.csv")) if g["name"]==name and
                      g["variant"] in ("r_outer","g_outer","z_outer")]
        assert len(geometries)==3
        for geometry in geometries:
            basis = design(source,d,geometry)[1]*weight[:,None]
            for j, other in enumerate(objects[1:],1):
                dx,dy=coords[0].spherical_offsets_to(coords[j])
                separation=coords[0].separation(coords[j]).arcsec
                pa=coords[0].position_angle(coords[j]).to_value(u.rad)-np.deg2rad(d["beam_pa"])
                q=(separation*np.cos(pa)/d["beam_major"])**2+(separation*np.sin(pa)/d["beam_minor"])**2
                corr=float(cols[:,0]@cols[:,j])
                point_only=1-corr*corr
                nuisance=np.column_stack((basis,np.delete(cols,j,axis=1)))
                # Normalize columns to make the singular-value cutoff scale invariant.
                lengths=np.linalg.norm(nuisance,axis=0)
                nuisance=nuisance[:,lengths>1e-10*lengths.max()]/lengths[lengths>1e-10*lengths.max()]
                for cutoff in (1.e-8,1.e-5):
                    coef=np.linalg.lstsq(nuisance,cols[:,j],rcond=cutoff)[0]
                    residual=cols[:,j]-nuisance@coef
                    fraction=float(residual@residual)
                    assert 0 <= fraction <= point_only+1.e-7
                    rows.append(dict(name=name,primary=objects[0]["main_id"],secondary=other["main_id"],
                        geometry=geometry["variant"],rcond=cutoff,sep_arcsec=separation,
                        east_arcsec=dx.arcsec,north_arcsec=dy.arcsec,beam_major=d["beam_major"],
                        beam_minor=d["beam_minor"],separation_fwhm=np.sqrt(q),
                        response_at_secondary=np.exp(-4*np.log(2)*q),weighted_overlap=corr,
                        primary_coverage=coverage[0],secondary_coverage=coverage[j],
                        point_only_fraction=point_only,disc_and_points_fraction=fraction))
    assert len(rows)==18
    write(Path("overlap.csv"),rows)


if __name__ == "__main__":
    main()
