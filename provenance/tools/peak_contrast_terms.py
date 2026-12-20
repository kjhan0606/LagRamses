"""Decompose the QUMOND minus LCDM gas contrast at fixed expansion factor."""
import json
from pathlib import Path
import sys

import numpy as np
from peak_density_growth import snapshot
from peak_seed_force_audit import read
from peak_paired_shells import vertex, radii, dx, measure
from peak_eint_gate import reject_negative_internal_energy


def split(x):
    # Form the small difference directly, never from two LCDM-sized residuals.
    q, n, l = (x[k] for k in "qnl")
    qi, li = x["q_ic"], x["l_ic"]
    terms = dict(seed=qi-li, other_evolution=(n-qi)-(l-li), gravity=q-n)
    np.testing.assert_allclose(sum(terms.values()), q-l, atol=2.e-15, rtol=1.e-12)
    return terms, q-l, q-qi


def spatial(x, count):
    # All fields share the L14 grid. Average before removing the common basis.
    w=128//count
    pos=np.indices((count,)*3).reshape(3,-1).T
    basis=np.linalg.qr(np.column_stack((np.ones(len(pos)),pos-pos.mean(0))),mode="reduced")[0]
    terms, gap, growth=split(x)
    out={}
    for mode,k in (("centered",1),("detrended",4)):
        def project(a):
            v=a.reshape(count,w,count,w,count,w).mean((1,3,5)).ravel()
            return v-basis[:,:k]@(basis[:,:k].T@v)
        diff=project(gap)
        change=project(growth)
        norm2=diff@diff
        assert norm2>0 and change@change>0
        vals={name:project(v) for name,v in terms.items()}
        np.testing.assert_allclose(sum(vals.values()),diff,atol=3.e-15,rtol=1.e-12)
        proj={name:(v@diff)/norm2 for name,v in vals.items()}
        np.testing.assert_allclose(sum(proj.values()),1,atol=1.e-12,rtol=0)
        rms=lambda a: np.sqrt(np.mean(a*a))
        g=vals["gravity"]
        out[mode]=dict(block_kpc_h=w*dx, gap_rms=rms(diff), projection=proj,
                       term_rms={name:rms(v) for name,v in vals.items()},
                       gravity_over_gap=rms(g)/rms(diff), q_change_rms=rms(change),
                       gravity_over_q_change=rms(g)/rms(change),
                       gravity_projection_on_q_change=(g@change)/(change@change))
    return out


def run(site,mode):
    step={"early":8,"pilot":160,"late":160,"320":320}[mode]
    epoch={8:.01007596192292711,160:.011699877790578905,320:.01387312356273937}[step]
    centre=vertex(site)
    data={m+"_ic":read(m,root=site,centre=centre).astype(float) for m in "ql"}
    for m in "qnl":
        root=Path(site,m)
        reject_negative_internal_energy((root/f"rank_{i}.log").read_text() for i in range(8 if m=="l" else 16))
        index={"q":3,"n":2,"l":1}[m] if step==320 else (2 if m=="q" and step==160 else 1)
        from peak_density_growth import snapshot_number
        index = snapshot_number(site, m, step, index)
        a,data[m]=snapshot(m,index,step,root=root,centre=centre)
        np.testing.assert_allclose(a,epoch,rtol=1.e-10,atol=0)
    ref=json.loads(Path("reference.json").read_text())
    rows=[]
    for r in radii:
        low,high=[measure(data,r,t) for t in (8,16)]
        if mode=="pilot":
            # The pilot archive used 16 and 32 samples along each axis.
            previous=ref["runs"]["late14"]["rows"][str(r)]["coarse"]
        else:
            previous=ref[site]["radii"][str(r)]["fine"]
        for m in data if mode in ("pilot","early") else ("q_ic","l_ic"):
            np.testing.assert_allclose(high[m]["excess"],previous[m]["excess"],rtol=1.e-10,atol=1.e-18)
        row={m:high[m]["excess"] for m in data}
        terms,gap,growth=split(row)
        np.testing.assert_allclose(terms["gravity"],high["q"]["change"]-high["n"]["change"],atol=1.e-19,rtol=1.e-10)
        rows.append(dict(kpc_h=r*dx,excess=row,terms=terms,q_minus_l=gap,q_change=growth,
                         quadrature_shift=terms["gravity"]-low["gravity_difference"]))
    return dict(site=site,mode=mode,step=step,aexp=epoch,centre=centre.tolist(),shells=rows,
                spatial={c:spatial(data,c) for c in (32,16,8)})


if __name__=="__main__":
    t,d,g=split(dict(q=1.,n=3.,l=2.,q_ic=1.,l_ic=4.))
    assert t==dict(seed=-3.,other_evolution=4.,gravity=-2.) and d==-1. and g==0.
    print(json.dumps(run(*sys.argv[1:]),indent=2,allow_nan=False))
