"""Reconstruct thermal and kinetic energy changes from the two HLLC event records."""
from decimal import Decimal as D, getcontext
from pathlib import Path
import json
getcontext().prec=60
trace=json.loads(Path("summary.json").read_text())
assert trace["steps"]==311
events={}
for line in Path("events.txt").read_text().splitlines():
    if not line.startswith("RAR_QUMOND_HLLC_CELL_V1"):
        continue
    _,step,level,owner,stage,cell,*data=line.split()
    key=(int(step)+1,int(owner),int(cell))
    assert level=="8" and len(data)==12 and (key,int(stage)) not in events
    events[key,int(stage)]=tuple(map(D,data))
assert len(events)==trace["nonpositive_stage_records"]
rows=[]
for cell in trace["cells"]:
    key=tuple(cell[k] for k in ("step","owner","cell"))
    if (key,0) not in events or (key,1) not in events:
        rows.append(dict(key=key,paired=False))
        continue
    pre,post=events[key,0],events[key,1]
    assert pre[:3]==post[:3] and pre[5:8]==post[5:8] and pre[9:]==post[9:]
    rho0,rho,e0,ef,shadow,work,floor,E0,Ef,*impulse=pre
    ek,Ek=post[3],post[8]
    K0,Kf,Kk=E0-e0,Ef-ef,Ek-ek
    assert min(K0,Kf,Kk)>0 and e0>0 and ef<=0 and ek<=0
    # The second stage preserves post-flux thermal energy. Its kinetic
    # energy therefore also tests the hypothetical old-work calculation.
    tol=D(128)*D(2)**(-52)*max(abs(x) for x in [E0,Ef,Ek,K0,Kf,Kk,work])
    fixed=Ef+work-Kk
    assert abs(fixed-shadow)<=tol and abs(ek-ef)<=tol
    assert abs((Ef-E0)-(Kf-K0)-(ef-e0))<=tol
    assert abs((Ek-Ef)-(Kk-Kf))<=tol
    rows.append(dict(key=key,paired=True,rho0=rho0,rho=rho,
        initial_thermal=e0,after_flux=ef,after_kick=ek,initial_floor=floor,
        flux_total_change=Ef-E0,flux_kinetic_change=Kf-K0,flux_thermal_change=ef-e0,
        kick_total_change=Ek-Ef,kick_kinetic_change=Kk-Kf,kick_thermal_change=ek-ef,
        old_momentum_work=work,shadow_reported=shadow,shadow_reconstructed=fixed,
        fixed_flux_positive=fixed>tol,roundoff_tolerance=tol,
        negative_to_tolerance=abs(ef)/tol,initial_to_floor=e0/floor))
# Compare only the rounded quantities actually reported by the original diagnostic.
match=[r for r in rows if r["paired"] and r["key"][:2]==(311,13)
       and abs(r["rho"]-D(".9103"))<=D(".00005")
       and abs(r["after_kick"]+D("5.233e-14"))<=D("5e-18")]
print(json.dumps(dict(original_rounded_matches=len(match),events=rows),
                 default=float,allow_nan=False,indent=2))
