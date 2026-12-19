"""Separate roundoff in deposits, inventories and input yield residuals."""
import bisect
from collections import defaultdict
from decimal import Decimal as D, getcontext
import json
import math
from pathlib import Path
import struct
import sys

getcontext().prec=70


def decode(raw):
    values=[struct.unpack(">d",bytes.fromhex(h))[0] for h in raw]
    assert all(map(math.isfinite,values))
    return values


def receipts(mode,start):
    totals={}
    rows={}
    enriched={}
    for rank in range(1,5):
        pending=[]
        with open(f"{mode}/rank_{rank-1}.log") as stream:
            for line in stream:
                if "RAR_RETURN_" not in line:
                    continue
                tag,*tokens=line.split()
                if tag=="RAR_RETURN_WIDE_V1":
                    stage=tokens[0]
                    assert int(tokens[1])==rank and len(tokens)==22
                    key=(int(tokens[2]),rank,stage)
                    assert key not in totals
                    totals[key]=list(map(D,tokens[3:]))
                if tag=="RAR_RETURN_CHANNEL_V1":
                    assert len(tokens)==28 and int(tokens[0])==1  # only young winds
                    pending.append(decode(tokens[1:]))
                if tag=="RAR_RETURN_ROW_V1":
                    task,i,k,cell=map(int,tokens[:4])
                    assert task==rank and (i,k) not in rows and len(tokens)==63
                    v,scale,*fields=decode(tokens[4:])
                    assert v>0 and scale>0
                    rows[i,k]=(v,scale,fields[:19],fields[19:38],fields[38:])
                if tag=="RAR_RETURN_SSP_V1":
                    task,i,k=map(int,tokens[:3])
                    a=decode(tokens[3:])
                    assert task==rank and len(a)==17 and a[-1]==0 and (i,k) not in enriched
                    assert len(pending)==1 and pending[0][:3]==a[:3],(task,i,k,pending)
                    ch=pending.pop()
                    assert [x-y for x,y in zip(ch[15:],ch[3:15])]==a[3:15]
                    enriched[i,k]=a
        assert not pending
    assert len(totals)==(200-start)*8 and all(start<=s<200 for _,s in rows)
    return totals,rows,enriched


def mesh(mode,start,events):
    totals,rows,sources=receipts(mode,start)
    assert set(sources)=={(e["id"],e["step"]) for e in events}
    measured=defaultdict(lambda:[D(0)]*19)
    requested=defaultdict(lambda:[D(0)]*19)
    worst=0
    for key,(v,scale,before,inc,after) in rows.items():
        for j,(x,y,z) in enumerate(zip(before,inc,after)):
            assert x+y==z,(key,j,x,y,z)
            change=D(z)-D(x)
            residual=change-D(y)
            worst=max(worst,float(abs(residual)/D(math.ulp(z))))
            measured[key[1]][j]+=change*D(v)
            requested[key[1]][j]+=D(y)*D(v)
    assert worst<=.5
    discrepancies=[]
    for k in range(start,200):
        def total(stage):
            return [sum(totals[k,r,stage+"_native_return"][j] for r in range(1,5)) for j in range(19)]
        for j,(x,y) in enumerate(zip(total("before"),total("after"))):
            d=y-x
            actual=measured[k][j]
            source=requested[k][j]
            bound=D("2e-12")*max(abs(x),abs(y))+D("1e-8")*abs(actual)+D("1e-21")
            discrepancies.append(dict(step=k,field=j+1,wide_change=float(d),cell_change=float(actual),
                                      staged=float(source),wide_residual=float(d-actual),
                                      ratio=float(abs(d-actual)/bound),
                                      staged_ratio=float(abs(d-source)/bound)))
    trace=[]
    for (i,k),a in sorted(sources.items()):
        v,scale,x,y,z=rows[i,k]
        expected=a[3:15]
        delta=[q*v*scale for q in [y[0],*y[6:17]]]
        for lhs,rhs in zip(delta,expected):
            assert math.isclose(lhs,rhs,rel_tol=1e-13),(i,k,lhs,rhs)
        assert math.isclose(y[5]*v*scale,a[15],rel_tol=1e-13)
        actual=[(z[j]-x[j])*v*scale for j in [0,*range(6,17)]]
        trace.append(dict(id=i,step=k,ages_gyr=a[:2],initial_msun=a[2],source_mass=a[3],
                          h_he_requested=expected[1:3],h_he_actual=actual[1:3],
                          h_he_ulp_msun=[math.ulp(z[j])*v*scale for j in [6,7]],
                          residual_msun=math.fsum([a[3],*[-e for e in a[4:15]]]),
                          tracked_metals_msun=math.fsum(a[6:15]),metal_field_msun=a[15]))
    assert {94,95,96}=={i for i,k in sources}
    return dict(nonzero_rows=len(rows),largest_cell_error_ulp=worst,
                x197=next(d for d in discrepancies if d["field"]==2 and d["step"]==197),
                peak_ratio=max(discrepancies,key=lambda d:d["ratio"]),
                peak_staged_ratio=max(d["staged_ratio"] for d in discrepancies),
                failed_wide=[d for d in discrepancies if d["ratio"]>1],
                enriched=trace)


def original_winds(filename,minimum,events):
    # Integrate the Kroupa mass fractions directly over the union of all
    # nearest-mass intervals for one source node. Split at the 40 Msun seam.
    table=defaultdict(list)
    with open(filename) as stream:
        for line in stream:
            if not line.strip() or line.startswith("#"):
                continue
            parts=line.split()
            if int(parts[0])!=1 or float(parts[2])!=minimum:
                continue
            m=float(parts[1])
            values=[float(parts[4]),*map(float,parts[10:21])]
            table[m].append((float(parts[3])*1.e-9,values))
    def integral(lo,hi):
        return (lo**(-.3)-hi**(-.3))/.3
    norm=2*(.5**.7-.08**.7)/.7+integral(.5,600.)
    weights={}
    for lo,hi in [(2.,40.),(40.,600.)]:
        group=sorted(m for m in table if (m<40)==(lo<40))
        assert group
        edges=[lo]+[(x+y)/2 for x,y in zip(group,group[1:])]+[hi]
        for i,m in enumerate(group):
            weights[m]=integral(edges[i],edges[i+1])/norm/m
    assert math.isclose(math.fsum(m*w for m,w in weights.items()),integral(2,600.)/norm,rel_tol=1e-13)
    def interpolate(m,age):
        times,entries=zip(*table[m])
        assert times[0]<=age<times[-1],(m,age,times[0],times[-1])
        j=bisect.bisect_right(times,age)
        f=(age-times[j-1])/(times[j]-times[j-1])
        return [(1-f)*x+f*y for x,y in zip(entries[j-1],entries[j])]
    results=[]
    for event in events:
        t0,t1=event["ages_gyr"]
        terms=[]
        for m,w in weights.items():
            change=[(b-a)*w*event["initial_msun"]
                    for a,b in zip(interpolate(m,t0),interpolate(m,t1))]
            residual=math.fsum([change[0],*[-v for v in change[1:]]])
            terms.append((m,change[0],residual,math.fsum(change[3:])))
        mass,res,heavy=[math.fsum(t[j] for t in terms) for j in (1,2,3)]
        if "source_mass" in event:
            assert math.isclose(mass,event["source_mass"],rel_tol=1.e-9),(mass,event)
            assert math.isclose(heavy,event["tracked_metals_msun"],rel_tol=1.e-9),(heavy,event)
            assert abs(res-event["residual_msun"])<1.e-10*mass,(res,event)
        peak=max(terms,key=lambda v:abs(v[2]))
        results.append(dict(id=event["id"],step=event["step"],mass_msun=mass,
                            unassigned_msun=res,tracked_heavy_msun=heavy,
                            largest_node_msun=peak[0],largest_node_residual_msun=peak[2]))
    return results


if __name__=="__main__":
    summary=json.loads(Path("summary.json").read_text())
    results=dict(continuous=mesh("continuous",190,summary["enriched_continuous"]),
                 resumed=mesh("resume",197,summary["enriched_resumed"]))
    results["winds"]=original_winds(sys.argv[1],summary["lookup_min"],results["continuous"]["enriched"])
    print(json.dumps(results,indent=2,allow_nan=False))
