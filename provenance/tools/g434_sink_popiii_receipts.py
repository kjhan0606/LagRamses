"""Audit serial Pop III mass, energy and element transactions in the sink fixture."""
from pathlib import Path
import json
import math
import re
import sys

root=Path(sys.argv[1])

def records(text,tag,n):
    lines=iter(text.splitlines()); out=[]
    for line in lines:
        if tag not in line: continue
        fields=line.split(tag,1)[1].split()
        while len(fields)<n:
            more=next(lines,None)
            if more is None or 'RAR_' in more: raise ValueError(f'truncated {tag}')
            fields.extend(more.split())
        if len(fields)!=n: raise ValueError(f'bad {tag} field count')
        row=[float(re.sub(r'^([-+0-9.]+)([-+]\d{3})$',r'\1E\2',x.replace('D','E'))) for x in fields]
        if not all(map(math.isfinite,row)): raise ValueError(f'nonfinite {tag}')
        out.append(row)
    return out

result={}
for case in ('r1_old','r1_new'):
    text=(root/case/'run.log').read_text()
    p=records(text,'RAR_POPIII_V1',12)
    c=records(text,'RAR_STELLAR_COMMIT_V1',28)
    elements=records(text,'RAR_STELLAR_ELEMENT_V1',9)
    commits={tuple(row[:5]):row for row in c}
    if not p or len(commits)!=len(c): raise ValueError(f'{case}: missing or duplicate commits')
    positive=[r for r in p if r[8]>0 and r[9]>0]
    if not positive: raise ValueError(f'{case}: no positive primordial return')
    for r in p:
        if tuple(r[:5]) not in commits: raise ValueError(f'{case}: missing primordial commit')
    seen=set()
    for e in elements:
        key=tuple(e[:5]); element=int(e[5]); field=int(e[6]); requested=e[7]; deposited=e[8]
        if key not in commits or (key,element) in seen or not 1<=element<=11 or field!=6+element:
            raise ValueError(f'{case}: invalid element receipt')
        if requested<0 or deposited<0 or (requested>0 and deposited==0) or abs(requested-deposited)>1e-8*requested:
            raise ValueError(f'{case}: element mismatch {requested} {deposited}')
        seen.add((key,element))
    if len(seen)!=11*len(c): raise ValueError(f'{case}: missing element receipts')
    for r in c:
        debit,gas,metal=r[6],r[10],r[15]
        if min(debit,gas,metal)<0 or abs(debit-gas)>1e-18+1e-8*debit:
            raise ValueError(f'{case}: particle/gas mass mismatch')
        if metal>gas*(1+1e-8): raise ValueError(f'{case}: metals exceed returned gas')
    result[case]={'primordial_transactions':len(p),'positive_mass_and_energy_transactions':len(positive),
                  'all_stellar_commits':len(c),'element_receipts':len(elements),
                  'primordial_returned_mass_msun_sum':math.fsum(r[8] for r in p),
                  'primordial_injected_energy_erg_sum':math.fsum(r[9] for r in p),
                  'latest_stellar_age_myr':1000*max(r[6] for r in p)}
print(json.dumps({'serial_cases':result,'limitation':'Parallel combined logs may interleave records; these transaction and element checks are serial only.'},indent=2,allow_nan=False))
