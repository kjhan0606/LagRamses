"""Position-only Kourkchi & Tully associations, with a DR1 replay."""
from collections import Counter
import numpy as np
from astropy.coordinates import SkyCoord
from pathlib import Path
from rar_paper2_wallaby_optical_geometry import read,write

base=Path("provenance/results")
legacy=read(base/"wallaby_dr1_paper2_identity/kt_group_matches.csv")
old={r["pgc"]:r["group_pgc"] for r in legacy}
catalog={}
for line in Path("kt.txt").read_bytes().splitlines():
    if not line[:7].strip().isdigit():
        continue
    pgc=line[:7].strip().decode()
    assert pgc not in catalog
    catalog[pgc]=dict(pgc=pgc,common_name=line[8:36].strip().decode("latin1"),
                      ra=float(line[37:45]),dec=float(line[46:54]),group_pgc=line[134:141].strip().decode())
for row in legacy:
    ref=catalog[row["pgc"]]
    assert ref["group_pgc"]==row["group_pgc"]
    assert (ref["ra"],ref["dec"])==(float(row["ra"]),float(row["dec"]))
all_rows=list(catalog.values())
sky=SkyCoord([r["ra"] for r in all_rows],[r["dec"] for r in all_rows],unit="deg")
frame={r["name"]:r for r in read(base/"wallaby_dr2h_paper2_frame/frame.csv") if r["disposition"]=="review_imaging"}
opt=read(Path("geometry_summary.csv"))
assert len(opt)==len({r["name"] for r in opt})==26
rows=[]
for r in opt:
    hi=frame[r["name"]]
    row=dict(name=r["name"],status=r["status"])
    rows.append(row)
    if r["status"]!="profile_measured":
        continue
    origin=SkyCoord(float(hi["ra"]),float(hi["dec"]),unit="deg")
    x,y=float(r["east_r_arcsec"]),float(r["north_r_arcsec"])
    centre=origin.directional_offset_by(np.arctan2(x,y),np.arctan(np.hypot(x,y)*np.pi/648000))
    sep=centre.separation(sky).arcsec
    nearby=np.flatnonzero(sep<=30)
    row.update(centre_ra=centre.ra.deg,centre_dec=centre.dec.deg,
               within_30=len(nearby),candidate_pgcs=" ".join(all_rows[i]["pgc"] for i in nearby))
    if len(nearby)==1:
        i=nearby[0]
        record=all_rows[i]
        assert record["group_pgc"].isdigit()
        row.update(**record,separation_arcsec=sep[i],dr1_same_galaxy=int(record["pgc"] in old),
                   dr1_shared_group=int(record["group_pgc"] in old.values()))
groups=Counter(r["group_pgc"] for r in rows if "group_pgc" in r)
for r in rows:
    if "group_pgc" in r:
        r["dr2h_in_group"]=groups[r["group_pgc"]]
write(Path("associations.csv"),rows)
write(Path("members.csv"),[r for r in all_rows if r["group_pgc"] in groups])
print("Optical profiles",sum("within_30" in r for r in rows))
print("Unique 30 arcsec associations",sum(groups.values()),"distinct group IDs",len(groups))
print("Matched to same DR1 PGC",sum(r.get("dr1_same_galaxy",0) for r in rows))
print("Shared group with DR1",sum(r.get("dr1_shared_group",0) for r in rows))
print("Group multiplicities",dict(groups))
