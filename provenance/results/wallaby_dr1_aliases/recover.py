"""Recover identity fields for the seven photometric candidates from SIMBAD through Sesame."""
import csv
import hashlib
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

src, out = map(Path, sys.argv[1:3])
with (src/"kt_group_matches.csv").open() as stream:
    groups = list(csv.DictReader(stream))
with (src/"crossmatch.csv").open() as stream:
    ids = list(csv.DictReader(stream))
records = []
for group in groups:
    name = group["name"]
    url = "https://cds.unistra.fr/cgi-bin/nph-sesame/-oxI/S?" + urllib.parse.quote("LEDA " + group["pgc"])
    with urllib.request.urlopen(url, timeout=30) as response:
        data = response.read()
    resolver, = ET.fromstring(data).findall("./Target/Resolver[oid]")
    oid = resolver.findtext("oid")
    assert oid in {i["oid"] for i in ids if i["name"] == name}
    names = {resolver.findtext("oname"), *[i.text for i in resolver.findall("alias")]}
    assert all(names)
    for alias in sorted(names):
        records.append(dict(wallaby=name, pgc=group["pgc"], oid=oid, simbad=resolver.findtext("oname"),
                            alias=alias,query=url,response_sha256=hashlib.sha256(data).hexdigest()))
    print(name,group["pgc"],oid,len(names),name in names,flush=True)
assert len({r["oid"] for r in records}) == len(groups) == 7
with (out/"aliases.csv").open("w",newline="") as stream:
    writer=csv.DictWriter(stream, records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
