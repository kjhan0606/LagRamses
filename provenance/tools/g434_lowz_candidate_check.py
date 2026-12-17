"""Check opt-in low-Z table lookup without altering stellar metallicities."""
from pathlib import Path
import json
import math
import re
import struct
import sys

root=Path(sys.argv[1]);result={}

def records(text,tag,n):
    it=iter(text.splitlines());out=[]
    for line in it:
        if tag not in line: continue
        f=line.split(tag,1)[1].split()
        while len(f)<n:
            more=next(it,None)
            if more is None or 'RAR_' in more: raise ValueError(f'truncated {tag}')
            f.extend(more.split())
        if len(f)!=n: raise ValueError(f'wrong record length {tag}')
        row=[float(re.sub(r'^([-+0-9.]+)([-+]\d{3})$',r'\1E\2',x.replace('D','E'))) for x in f]
        if not all(map(math.isfinite,row)): raise ValueError('nonfinite receipt')
        out.append(row)
    return out

for case in ('zero','subgrid_off','subgrid_on','edge','low'):
    run=root/case/'run'; log=(run/'run.log').read_text(); status=int((run/'srun.status').read_text())
    if case=='subgrid_off':
        if status==0 or 'High-mass previous cumulative failed:' not in log or 'Phase 0 source evaluation failed:' not in log:
            raise ValueError('default sub-grid case did not fail closed')
        result[case]={'srun_status':status,'outcome':'expected_unsupported'}
        continue
    if status or 'Run completed' not in log: raise ValueError(f'{case} did not complete')
    if case=='subgrid_on':
        if 'RAR_LOWZ_TABLE_FLOOR_ENABLED_V1' not in log or 'RAR_LOWZ_TABLE_FLOOR_APPLIED_V1' not in log:
            raise ValueError('floor was not exercised')
        if 'RAR_POPIII_V1' in log: raise ValueError('positive-Z star used the primordial branch')
    if case=='zero' and 'RAR_POPIII_V1' not in log: raise ValueError('zero-Z Pop III not exercised')
    commits=records(log,'RAR_STELLAR_COMMIT_V1',28)
    elements=records(log,'RAR_STELLAR_ELEMENT_V1',9)
    bykey={tuple(c[:5]):c for c in commits};seen=set()
    if not commits or len(bykey)!=len(commits): raise ValueError(f'{case}: missing/duplicate commits')
    for e in elements:
        key=tuple(e[:5]);element=int(e[5]);field=int(e[6]);requested=e[7];deposited=e[8]
        if key not in bykey or (key,element) in seen or not 1<=element<=11 or field!=6+element:
            raise ValueError(f'{case}: invalid element receipt')
        if requested<0 or deposited<0 or (requested>0 and deposited==0) or abs(requested-deposited)>1e-8*requested:
            raise ValueError(f'{case}: element transfer mismatch')
        seen.add((key,element))
    if len(seen)!=11*len(commits): raise ValueError(f'{case}: missing element receipts')
    for c in commits:
        if min(c[6],c[10],c[15])<0 or abs(c[6]-c[10])>1e-18+1e-8*c[6]:
            raise ValueError(f'{case}: mass transfer mismatch')
    star_z=[]
    for line in (run/'sink_tree_audit_rank00000001.txt').read_text().splitlines():
        f=line.split()
        if f[0]=='P' and f[1]=='2' and f[2]=='after' and int(f[7])==1:
            if len(f)!=22 or not int(f[16])&2: raise ValueError('missing particle Z')
            star_z.append(struct.unpack('=d',struct.pack('=q',int(f[18])))[0])
    if not star_z: raise ValueError(f'{case}: no second-rebuild stars')
    if case=='subgrid_on' and (len(star_z)!=38 or any(z!=2.**-40 for z in star_z)):
        raise ValueError('floor changed stored stellar Z')
    result[case]={'srun_status':status,'stellar_commits':len(commits),'element_receipts':len(elements),
                  'second_rebuild_stars':len(star_z),'second_rebuild_min_z':min(star_z),
                  'second_rebuild_max_z':max(star_z),'floor_applied_records':log.count('RAR_LOWZ_TABLE_FLOOR_APPLIED_V1')}
print(json.dumps({'cases':result,'scope':'Opt-in, uncalibrated nearest-grid source extrapolation; true stellar Z is preserved. No restart validation.'},indent=2))
