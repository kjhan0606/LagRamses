"""Extract only identifiers, coordinates and HI ellipse geometry from LVHIS."""
import csv
from pathlib import Path
import hashlib
import re
import subprocess
import sys

pdf = Path(sys.argv[1])
assert hashlib.sha256(pdf.read_bytes()).hexdigest() == '9f28a458042db7fa98924dee886928938eddfcfbe75d1196faf0103844ed3326'
paper = subprocess.check_output(['pdftotext','-layout',str(pdf),'-'],text=True)
lines = paper.split("Table 6. ATCA")[1].splitlines()[6:]
rows = [x for x in lines if x.strip()][:82]
with open('positions.csv') as f:
    pos = list(csv.DictReader(f))
assert [int(x['id']) for x in pos] == list(range(1,88))
assert len(rows) == 82
rows[4],rows[6] = rows[6],rows[4]

def key(s):
    return re.sub('[^A-Z0-9]','',s.upper())

out = []
for p,x in zip(pos,rows):
    name = x[18:35].strip()
    if name == 'new':
        name = x[:18].strip()
    if name == 'NGC 5236':
        name = 'M 83'
    assert key(name) and key(p['name']).startswith(key(name)), (name,p)
    r,i = x[61:68].strip(),x[68:76].strip()
    if i == '—':
        assert r in ('—','(814)')
        r = i = ''
    else:
        assert int(r)>0 and 0<int(i)<90
    out.append([p['id'],r,i])
with open('ellipse.csv','x') as f:
    w = csv.writer(f,lineterminator='\n')
    w.writerow(['id','rhi_arcsec','inc_deg'])
    w.writerows(out)
