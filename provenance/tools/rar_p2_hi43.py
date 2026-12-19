"""Pre-velocity audit of H I radial support outside the DR10 imaging footprint."""
from pathlib import Path
import json
import math
import numpy as np
from rar_paper2_wallaby_hi_radial import read, read_maps, design, fit_profile
from rar_paper2_wallaby_optical_geometry import write, angle_difference


def keyed(path):
    rows = read(Path(path))
    result = {r["name"]:r for r in rows}
    assert len(rows)==len(result)
    return result


def moments(data, mode):
    ok = data["valid"]
    xy = np.stack([data["east"][ok], data["north"][ok]])
    weight = np.maximum(data["image"][ok], 0.)
    if mode == "mask":
        weight = np.ones_like(weight)
    weight /= weight.sum()
    centre = xy @ weight
    d = xy-centre[:,None]
    cov = (d*weight) @ d.T
    if mode != "mask" and mode != "raw":
        pa = np.deg2rad(data["beam_pa"])
        rot = np.array([[np.sin(pa),np.cos(pa)], [np.cos(pa),-np.sin(pa)]])
        cov -= rot @ np.diag([data["beam_major"]**2,data["beam_minor"]**2]) @ rot.T / (8*np.log(2))
    w,axes = np.linalg.eigh(cov)
    if not np.isfinite(w).all() or w[0]<=0:
        raise ValueError("Unresolved projected minor axis")
    q = math.sqrt(w[0]/w[-1])
    inc = math.degrees(math.acos(q))
    pa = math.degrees(math.atan2(*axes[:,1])) % 180
    if mode=="catalogue":
        centre = np.zeros(2)
    return dict(variant=mode,east_arcsec=centre[0],north_arcsec=centre[1],pa_deg=pa,inclination_deg=inc)


def control():
    x,y = np.indices((151,151))-75
    t = math.radians(34)
    a,b = x*math.sin(t)+y*math.cos(t),x*math.cos(t)-y*math.sin(t)
    data = dict(valid=x==x,east=x,north=y,beam_major=7.,beam_minor=4.,beam_pa=34.)
    data["image"]=np.exp(-.5*(a*a/(100+49/(8*np.log(2)))+b*b/(25+16/(8*np.log(2)))))
    m = moments(data,"flux")
    np.testing.assert_allclose([m["pa_deg"],m["inclination_deg"]],[34.,60.],atol=1e-7,rtol=0)


def main():
    control()
    footprint = keyed("footprint.csv")
    maps,counts,audit = map(keyed, ("merged_manifest.csv","manifest.csv","merged_audit.csv"))
    geom,old,decision = map(keyed,("geometry_summary.csv","hi_summary.csv","decisions.csv"))
    catalogue = {(r["team_release"],r["name"]):r for r in read(Path("source_metadata.csv"))}
    assert len(footprint)==55 and footprint.keys()==maps.keys()==counts.keys()==audit.keys()
    primary = [k for k,v in footprint.items() if int(v["primary_priority"])]
    assert len(primary)==43 and len(geom)==26
    assert {k for k in primary if int(footprint[k]["dr10_centre"])}==geom.keys()==old.keys()==decision.keys()
    results,allfits,profiles,orientations = [],[],[],[]
    for name in primary:
        src = audit[name]
        meta = catalogue[src["team_release"],name]
        assert float(meta["qflag"])==0 and maps[name]["plane"]==counts[name]["plane"]
        assert maps[name]["id"]==counts[name]["id"]==meta["id"]
        for row, suffix in ((maps[name],"_mom0.fits"),(counts[name],"_chan.fits")):
            assert Path(row["file"]).name==row["file"] and row["file"].endswith(suffix)
        data = read_maps(src,maps,counts,Path(maps[name]["map_dir"]),Path("channel_count"))
        result = dict(name=name,release=src["team_release"],dr10=int(name in geom),
                      optical_status=geom[name]["status"] if name in geom else "outside_dr10",
                      status="pending",detail="",beam_arcsec=data["beam_major"])
        results.append(result)
        fits = []
        try:
            for mode in ("flux","raw","mask","catalogue"):
                geometry = moments(data,mode)
                orientations.append(dict(name=name,**geometry))
                i = geometry["inclination_deg"]
                if mode=="flux":
                    result.update(hi_inc_deg=i, hi_pa_deg=geometry["pa_deg"])
                    if result["optical_status"]=="profile_measured":
                        g = geom[name]
                        result.update(inc_offset_deg=i-float(g["inclination_r_deg"]),
                            pa_abs_offset_deg=angle_difference(geometry["pa_deg"],float(g["pa_r_deg"])),
                            centre_offset_beams=math.hypot(geometry["east_arcsec"]-float(g["east_r_arcsec"]),
                                geometry["north_arcsec"]-float(g["north_r_arcsec"]))/data["beam_major"])
                if math.cos(math.radians(i))<=.08:
                    raise ValueError("Minor axis unsuitable for thin-disc projection")
                prepared = design(src,data,geometry)
                variants = [(True,1.,mode)]
                if mode=="flux":
                    variants.extend([(True,.3,"weak"),(True,3.,"strong"),(False,1.,"uncorrected")])
                for correct,strength,label in variants:
                    f,p = fit_profile(src,data,meta,meta,geometry,prepared,correct,strength,label)
                    fits.append(f)
                    profiles.extend(p)
                del prepared
        except (ValueError,RuntimeError) as exc:
            result["detail"]=str(exc)
        allfits.extend(fits)
        if len(fits)==7:
            valid = [float(f["diameter_beams"]) for f in fits if f["supported_crossing"]]
            result.update(status="measured",supported=len(valid),min_diameter=min(valid,default=""),
                          max_diameter=max(valid,default=""),all_six=int(len(valid)==7 and min(valid)>=6),
                          rings=int(min(valid)//2) if len(valid)==7 else "",
                          inc_window=int(all(35<=f["inclination_deg"]<=75 for f in fits)),
                          nominal_diameter=fits[0]["diameter_beams"] if math.isfinite(fits[0]["diameter_beams"]) else "")
            if name in old and old[name]["status"]=="hi_profile_measured":
                result.update(optical_hi_pass=int(decision[name]["hi_pass"]),
                              optical_both_pass=int(decision[name]["imaging_pass"]))
        print(name,result["status"],result.get("supported"),result.get("rings"),flush=True)
    write(Path("audit.csv"),results)
    write(Path("orientations.csv"),orientations)
    write(Path("fits.csv"),allfits)
    write(Path("profiles.csv"),profiles)
    paired = [row for row in results if "optical_hi_pass" in row]
    angles = [row for row in results if "inc_offset_deg" in row]
    assert paired and angles
    matrix = [[sum(row["optical_hi_pass"]==i and row["all_six"]==j for row in paired)
               for j in (0,1)] for i in (0,1)]
    report = dict(control="Gaussian 34 degree PA and 60 degree inclination passed",
        frame=len(primary),with_angles=len(angles),paired=len(paired),
        optical_rows_gas_columns_fail_pass=matrix,
        median_absolute_geometry_differences={key:float(np.median([abs(row[key]) for row in angles]))
            for key in ("inc_offset_deg","pa_abs_offset_deg","centre_offset_beams")},
        outside_dr10=[r for r in results if not r["dr10"]],
        interpretation="Gas-only geometry is a diagnostic. No optical cut or independent kinematic eligibility assigned.")
    Path("summary.json").write_text(json.dumps(report,allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    main()
