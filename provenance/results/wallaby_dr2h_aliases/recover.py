"""Extract SIMBAD identity and position from CDS Sesame XML for the two PGC entries."""
import csv
import hashlib
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

root, out = map(Path, sys.argv[1:])
rows = []
for pgc in (44681, 963477):
    url = f"https://cds.unistra.fr/cgi-bin/nph-sesame/-oxI/S?LEDA%20{pgc}"
    raw = (root / f"rar_dr2h_sesame_{pgc}.xml").read_bytes()
    resolver, = ET.fromstring(raw).findall("./Target/Resolver[oid]")
    aliases = sorted({a.text.strip() for a in resolver.findall("alias")})
    if f"LEDA {pgc}" not in aliases:
        raise ValueError("PGC cross-identification missing")
    for name in aliases:
        rows.append(dict(pgc=pgc, oid=resolver.findtext("oid"), alias=name,
                         ra_deg=resolver.findtext("jradeg"), dec_deg=resolver.findtext("jdedeg"),
                         query=url, response_sha256=hashlib.sha256(raw).hexdigest()))
with out.open("x", newline="") as stream:
    w = csv.DictWriter(stream, rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
