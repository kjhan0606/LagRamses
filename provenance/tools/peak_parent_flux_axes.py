"""Resolve net changes in thermal energy by axis without ordering the axes."""
import csv
import json
import math
from pathlib import Path
from peak_parent_flux import thermal

def dot(x,y):
    return math.fsum(a*b for a,b in zip(x,y))

def split(u,du):
    end=[math.fsum([a,*b]) for a,b in zip(u,zip(*du))]
    assert min(u[0],end[0])>0
    v=[p/u[0] for p in u[1:4]]
    w=[p/end[0] for p in end[1:4]]
    # Exact discrete product rule for K = |p|^2/(2 rho).
    mean=[(a+b)/2 for a,b in zip(v,w)]
    change=[d[4]-dot(mean,d[1:4])+0.5*dot(v,w)*d[0] for d in du]
    residual=math.fsum(change)+thermal(u)-thermal(end)
    assert abs(residual)<1e-13*max(abs(u[4]),abs(end[4]))
    return change,thermal(end),residual

rows=json.loads(Path('flux.json').read_text())
ref={row['step']:row for row in rows}
labels=['hllc2','hllc1','hllc0','llf0','hllc2_no_predictor_force']
seen=set()
with open('axes.tsv','w') as f:
    out=csv.writer(f,delimiter='\t',lineterminator='\n')
    out.writerow("step_1based scheme dt_fraction initial final delta_x delta_y delta_z closure_error".split())
    for line in Path("rank_12.log").open():
        x=line.split()
        if not x or x[0]!='RAR_QUMOND_FLUX_V1':
            continue
        i,m,j=map(int,x[1:4])
        assert (i,m,j) not in seen and 1<=m<=5 and 0<=j<=4
        seen.add((i,m,j))
        h,*a=map(float,x[4:])
        assert math.isclose(h,.085/2**j) and len(a)==20
        u=a[:5]
        du=[a[k:k+5] for k in (5,10,15)]
        change,end,error=split(u,du)
        label=labels[m-1]
        assert thermal(u)==ref[i]['initial']
        assert math.isclose(end,ref[i][label][j],abs_tol=abs(u[4])*1e-13,rel_tol=0)
        out.writerow([i+1,label,2.**(-j),thermal(u),end,*change,error])
assert len(seen)==25*len(ref)
