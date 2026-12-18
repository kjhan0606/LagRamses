"""Fetch only Galactic reddening statistics at the two registered H I centres."""
from pathlib import Path
import hashlib
import math
import time
from urllib.parse import urlencode
from urllib.request import urlopen
from xml.etree import ElementTree as ET
from rar_paper2_wallaby_sps import read,write,main

base=Path("provenance/results")
targets=base/"rar_p2_dr2h_select_1773332/candidates.csv"
stars=base/"rar_p2_dr2h_profiles_1773173/stellar_profiles.csv"
rows=read(targets)
assert [r["name"] for r in rows]==["WALLABY J125956-192430","WALLABY J130235-113803"]
dust=[]
for source in rows:
    assert source["hold"]=="0"
    name,ra,dec=(source[k] for k in ("name","ra","dec"))
    url="https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?"+urlencode(
        dict(locstr=f"{ra} {dec} equ J2000",regSize="2.0"))
    with urlopen(url,timeout=80) as f:
        raw=f.read(1000001)
    assert len(raw)<1000001
    xml=ET.fromstring(raw)
    assert xml.get("status")=="ok"
    item,=[r for r in xml.findall("result") if r.findtext("desc").strip()=="E(B-V) Reddening"]
    stats=item.find("statistics")
    coord=stats.findtext("refCoordinate").split()
    assert abs(float(coord[0])-float(ra))<.0001 and abs(float(coord[1])-float(dec))<.0001
    path=Path(name.replace(" ","_")+".xml")
    path.write_bytes(raw)
    record=dict(name=name,ra=ra,dec=dec,url=url,file=path.name,status="retrieved",
                sha256=hashlib.sha256(raw).hexdigest())
    for key,tag in zip(("ebv_sfd_center","ebv_sfd_mean","ebv_sfd_std","ebv_sf_center"),
                       ("refPixelValueSFD","meanValueSFD","stdSFD","refPixelValueSandF")):
        value=float(stats.findtext(tag).split()[0])
        assert math.isfinite(value) and value>=0
        record[key]=value
    dust.append(record)
    time.sleep(2)
write(Path("reddening.csv"),dust)
main(targets,stars,Path("reddening.csv"),base/"wallaby_dr1_paper2_sps_templates",expected=2)
for source in rows:
    out=[r for r in read(Path("stellar_mass_summary.csv")) if r["name"]==source["name"]]
    assert len(out)==4
    for r in out:
        assert int(r["measured_annuli"])>=int(source["full_stellar_annuli"])
        assert 0<float(r["enclosed_stellar_mass_per_DA_Mpc2"])<math.inf
