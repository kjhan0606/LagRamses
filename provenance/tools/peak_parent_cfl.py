"""Conservative speed and gravity bounds from the 311-step QUMOND replay."""
from pathlib import Path
import math
import json
import csv

n=256**3
dx=1/256
dt=.085
limit=.4
rows={}
for rank in range(16):
    for line in Path(f"rank_{rank}.log").open():
        if not line.startswith("RAR_QUMOND_HLLC_V1 "):
            continue
        x=line.split()
        i,level,owner,stage,leaves,worst,neg,alt,healed,floors,bad=map(int,x[1:12])
        assert owner==rank+1 and level==8 and stage in (0,1)
        if stage:
            continue
        v=list(map(float,x[12:]))
        assert len(v)==7 and all(map(math.isfinite,v)) and min(v[3:6])>0
        assert math.isclose(v[6],dt/dx) and not (floors or bad)
        # 1773663 resets the count and index only on a negative event.
        if neg:
            assert (i,owner,neg)==(310,13,1) and v[1]<0
            worst=397413
        else:
            assert leaves==n//16 and worst>0 and v[1]>0
        assert (i,owner) not in rows
        rows[i,owner]=(v[1],owner,worst,v[3:6])
assert len(rows)==311*16
tokens=Path("rank_0.log").read_text().split()
epochs=[]
for j,tok in enumerate(tokens):
    if tok=="RAR_QUMOND_PUBLICATION_V1":
        pub=list(map(float,tokens[j+1:j+11]))
        assert pub[2]==n and pub[9]>0 and all(map(math.isfinite,pub))
    if tok=="RAR_QUMOND_EVOLVE_BEGIN_V1":
        i,t,h,saved,size=map(float,tokens[j+1:j+6])
        assert i==len(epochs) and t==saved==pub[1] and size==n and math.isclose(dt,h)
        epochs.append(pub[9])
assert len(epochs)==311
series=[]
for i,rms in enumerate(epochs):
    group=[rows[i,r] for r in range(1,17)]
    thermal,owner,cell,_=min(group)
    # Sum three separate maxima of |v + g dt/2| + c_s. Allow a
    # relative margin for printed values and the volume reduction.
    predicted=sum(max(r[3][d] for r in group) for d in range(3))*(1+1e-8)
    g2=math.sqrt(n)*rms*(1+1e-8)
    g1=math.sqrt(3)*g2
    wave=predicted+dt*g1/2
    # cmpdt floors dx*|g|_1/wave^2 at 1e-4.
    effective=max(g1,1e-4*wave**2/dx)
    hydro=(dt*wave+.5*dt**2*effective)/dx
    gravity=dt*math.sqrt(g2/dx)
    series.append((i+1,owner,cell,thermal,predicted*dt/dx,hydro,gravity))
assert series[-1][1:3]==(13,397413) and series[-1][3]<0
start=310
while start and series[start-1][1:3]==(13,397413):
    start-=1
with open("bounds.tsv","w") as f:
    writer=csv.writer(f,delimiter="\t",lineterminator="\n")
    writer.writerow("step owner local_cell minimum_thermal predicted_bound cmpdt_bound gravity_bound".split())
    writer.writerows(series)
out=dict(steps=len(series),limit=limit,first_step_of_final_minimum_streak=start+1,
         max_predicted_bound=max(r[4] for r in series),max_cmpdt_bound=max(r[5] for r in series),
         max_gravity_bound=max(r[6] for r in series))
out["both_bounds_below_limit"]=max(out["max_cmpdt_bound"],out["max_gravity_bound"])<limit
print(json.dumps(out,indent=2,allow_nan=False))
