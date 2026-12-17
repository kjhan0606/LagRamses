"""Require nonzero stellar metallicity in the second small-fixture rebuild."""
from pathlib import Path
import json
import math
import struct
import sys

root=Path(sys.argv[1])
result={}
for case in ('r1_old','r1_new','r8_old','r8_new'):
    values=[]
    for path in (root/case).glob('sink_tree_audit_rank*.txt'):
        for line in path.read_text().splitlines():
            f=line.split()
            if f[0]=='P' and f[1]=='2' and f[2]=='after' and int(f[7])==1:
                if len(f)!=22 or not int(f[16])&2: raise ValueError(f'{case}: missing metallicity')
                z=struct.unpack('=d',struct.pack('=q',int(f[18])))[0]
                if not math.isfinite(z) or z<=0: raise ValueError(f'{case}: invalid stellar metallicity {z}')
                values.append(z)
    if not values: raise ValueError(f'{case}: no stars')
    result[case]={'nonzero_metal_stars':len(values),'minimum_z':min(values),'maximum_z':max(values)}
print(json.dumps(result,indent=2,allow_nan=False))
