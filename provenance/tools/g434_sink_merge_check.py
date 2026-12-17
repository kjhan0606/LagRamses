"""Verify two loaded sinks merge and preserve their first cloud mass."""
from pathlib import Path
from collections import Counter
import json
import math
import re
import struct
import sys

root=Path(sys.argv[1])
result={}
for case in ('r1_old','r1_new','r8_old','r8_new'):
    log=(root/case/'run.log').read_text()
    if not re.search(r'Found\s+1\s+groups from\s*2\b',log):
        raise ValueError(f'{case}: no two-into-one merge reported')
    counts=Counter();masses=[]
    for path in (root/case).glob('sink_tree_audit_rank*.txt'):
        for line in path.read_text().splitlines():
            f=line.split()
            if f[0]=='P' and f[1]=='1' and f[2]=='after' and int(f[7])==2:
                if len(f)!=22: raise ValueError('Malformed particle row')
                counts[int(f[6])]+=1
                masses.append(struct.unpack('=d',struct.pack('=q',int(f[14])))[0])
    mass=math.fsum(masses)
    if set(counts)!={-1} or not math.isclose(mass,2e-8,rel_tol=1e-12):
        raise ValueError(f'{case}: cloud IDs={counts}, mass={mass}')
    result[case]={'sink_clouds_by_id':dict(counts),'post_merge_cloud_mass':mass}
print(json.dumps(result,indent=2,allow_nan=False))
