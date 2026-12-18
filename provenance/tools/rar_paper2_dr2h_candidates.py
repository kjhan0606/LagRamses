"""Reconstruct the imaging decision for every requested DR10 centre."""
from pathlib import Path
import sys
import math
from rar_paper2_wallaby_optical_geometry import read,write

def keyed(path):
    rows=read(path)
    data={r["name"]:r for r in rows}
    assert len(rows)==len(data)
    return data

def main(opt,hi):
    base=Path("provenance/results")
    audit=keyed(base/"rar_p2_dr2h_optical_1769304/merged_audit.csv")
    flags=keyed(base/"rar_p2_dr2h_confusion_1773318/review_flags.csv")
    notes={"WALLABY J134102-231256":"multiple_optical_sources",
           "WALLABY J132403-243940":"foreground_star",
           "WALLABY J131244-155218":"imaging_seam"}
    requested=keyed(opt/"requests.csv")
    geometry=keyed(opt/"geometry_summary.csv")
    optical=read(opt/"geometry_fits.csv")
    profiles=read(opt/"stellar_profiles.csv")
    hydrogen=keyed(hi/"hi_summary.csv")
    fits=read(hi/"hi_fits.csv")
    assert len(requested)==26 and requested.keys()==geometry.keys()==hydrogen.keys()
    decisions=[]
    candidates=[]
    for name in requested:
        g,h,m=geometry[name],hydrogen[name],audit[name]
        assert m["team_release"]==g["team_release"]==h["team_release"] and float(h["qflag"])==0
        action=flags.get(name,{}).get("action",notes.get(name,""))
        row=dict(name=name,optical_status=g["status"],hi_status=h["status"],review=action,
                 imaging_pass=0,hold=int(action=="hold_for_source_separation"))
        decisions.append(row)
        if g["status"]!="profile_measured":
            continue
        variants=[r for r in optical if r["name"]==name]
        rings=[r for r in profiles if r["name"]==name]
        assert len(variants)==4 and len(rings)==int(g["profile_annuli"])
        inclinations=[float(r["inclination_deg"]) for r in variants]
        ok=(all(35<=v<=75 for v in inclinations) and int(g["fit_variants_success"])==4
            and bool(rings) and all(float(r["coverage"])>=.8 for r in rings))
        row.update(optical_pass=int(ok),i_min=min(inclinations),i_max=max(inclinations),
                   min_coverage=g["min_coverage"],pa_spread_deg=g["pa_spread_deg"],
                   centre_spread_arcsec=g["centre_spread_arcsec"])
        if h["status"]!="hi_profile_measured":
            continue
        gas=[r for r in fits if r["name"]==name]
        assert len(gas)==len({r["variant"] for r in gas})==7
        supported=[float(r["diameter_beams"]) for r in gas if int(r["supported_crossing"])]
        resolved=len(supported)==7 and all(v>=6 for v in supported)
        assert int(ok)==int(h["optical_provisional_pass"])
        assert int(resolved)==int(h["all_variants_supported_six_beams"])
        row.update(hi_pass=int(resolved),supported=len(supported),imaging_pass=int(ok and resolved))
        if not (ok and resolved):
            continue
        beam=float(m["beam_major_arcsec"])
        radius=min(supported)*beam/2
        for j,r in enumerate(rings):
            assert math.isclose(float(r["inner_arcsec"]),j*beam,abs_tol=1e-6)
            assert math.isclose(float(r["outer_arcsec"]),(j+1)*beam,abs_tol=1e-6)
        n=sum(float(r["outer_arcsec"])<=radius+1e-6 for r in rings)
        candidates.append(dict(name=name,team_release=m["team_release"],ra=m["ra"],dec=m["dec"],
            redshift=m["redshift"],inclination_r_deg=g["inclination_r_deg"],qflag=h["qflag"],
            beam_major_arcsec=beam,diameter_min_beams=min(supported),diameter_max_beams=max(supported),
            supported_radius_arcsec=radius,full_stellar_annuli=n,review=action,hold=row["hold"]))
    write(Path("decisions.csv"),decisions)
    write(Path("candidates.csv"),candidates)
    print("Requested",len(decisions))
    for k in ("optical_pass","hi_pass","imaging_pass"):
        print(k,sum(r.get(k,0) for r in decisions))
    print("Imaging passes on hold",sum(r["hold"] for r in candidates))
    for r in candidates:
        print(r["name"],r["full_stellar_annuli"],r["review"])

if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
