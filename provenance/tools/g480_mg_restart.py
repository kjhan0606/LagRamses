"""Verify instrumented restart against the old restart, not the continuous run."""
from pathlib import Path
from math import isclose, sqrt
import re
import json

log = Path('run.log').read_text()
old = Path('previous.log').read_text()
for needle in ['FFTW3 CPU direct Poisson solver enabled','FFT direct solve DONE',
               'HDF5 PART backup files read completed','Run completed']:
    assert needle in log
assert not re.search(r'failed to converge|\b(?:nan|infinity|inf)\b|ERROR:',log,re.I)
def rows(text,prefix):
    return [s.split() for s in text.splitlines() if s.strip().startswith(prefix)]
for tag in ['G480_CENSUS','Main step=','==> Level=']:
    assert rows(log,tag)==rows(old,tag) and rows(log,tag),tag
assert len(rows(log,'G480_CENSUS'))==10
printed = re.findall(r'==> Level=\s*(\d+) Step=\s*(\d+) Error=\s*([\d.E+-]+)',log)
records = []
for tokens, match in zip(rows(log,'G480_MG_STOP'),printed,strict=True):
    lev,it = map(int,tokens[1:3])
    eps,err,res,initial,rho,floor = map(float,tokens[3:9])
    assert (lev,it)==tuple(map(int,match[:2]))
    assert isclose(err,float(match[2]),rel_tol=.00051)
    assert isclose(floor,1e-20*rho**2) and isclose(err,sqrt(res/(initial+floor)))
    rel,absolute,limit = err<eps,res<floor,it>=100
    assert tokens[9:]==['T' if x else 'F' for x in (rel,absolute,limit)]
    assert (rel or absolute) and not limit
    records.append(dict(level=lev,iteration=it,epsilon=eps,error=err,res2=res,initial2=initial,
                        floor=floor,relative=rel,absolute=absolute))
assert sum(r['level']==11 for r in records)==5
energy, = rows(log,'G480_ENERGY_REF')
assert int(energy[1])==2
report = dict(solves=records,energy_reference=float(energy[2]),integral=float(energy[3]),
              potential=float(energy[4]),kinetic=float(energy[5]))
Path('report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
