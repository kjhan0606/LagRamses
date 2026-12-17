"""Compare first-cohort stellar mass return at matching code ages."""
from pathlib import Path
import json
import math
import re
import struct
import sys

root=Path(sys.argv[1]); data={}
for case in ('subgrid_on','edge'):
    run=root/case/'run'; first={}
    for line in (run/'sink_tree_audit_rank00000001.txt').read_text().splitlines():
        f=line.split()
        if f[0]=='P' and f[1]=='2' and f[2]=='after' and int(f[7])==1:
            slot=int(f[5]);ident=int(f[6]);mass=struct.unpack('=d',struct.pack('=q',int(f[20])))[0]
            if slot in first or mass<=0: raise ValueError(f'{case}: invalid initial star')
            first[slot]=(ident,mass)
    if len(first)!=38: raise ValueError(f'{case}: expected 38 first-cohort stars')
    lines=iter((run/'run.log').read_text().splitlines());commits={}
    for line in lines:
        tag='RAR_STELLAR_COMMIT_V1'
        if tag not in line: continue
        f=line.split(tag,1)[1].split()
        while len(f)<28:
            more=next(lines,None)
            if more is None or 'RAR_' in more: raise ValueError('truncated commit')
            f.extend(more.split())
        if len(f)!=28: raise ValueError('bad commit')
        r=[float(re.sub(r'^([-+0-9.]+)([-+]\d{3})$',r'\1E\2',x.replace('D','E'))) for x in f]
        slot=int(r[2])
        if slot in first and slot not in commits:
            ident,mass=first[slot];commits[ident]=(r[4],r[6]/mass)
    if len(commits)!=38: raise ValueError(f'{case}: missing first-cohort commits')
    data[case]=commits
a,b=data['subgrid_on'],data['edge']
if set(a)!=set(b): raise ValueError('first-cohort IDs differ')
age_diffs=[abs(a[k][0]-b[k][0]) for k in a]
ret_diffs=[abs(a[k][1]-b[k][1])/max(abs(a[k][1]),abs(b[k][1]),1e-300) for k in a]
if max(ret_diffs)>1e-12: raise ValueError(f'first-return fraction relative difference {max(ret_diffs)}')
if max(age_diffs)>1e-12: raise ValueError(f'first-return code age difference {max(age_diffs)}')
print(json.dumps({'matched_first_cohort':len(a),'max_abs_code_age_difference':max(age_diffs),
                  'max_relative_return_fraction_difference':max(ret_diffs),
                  'interpretation':'One first-return interval at essentially matching age; not a full-time or restart equivalence.'},indent=2))
