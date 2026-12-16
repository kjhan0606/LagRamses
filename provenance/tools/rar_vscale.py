"""Independent stellar thickness stress test for fixed NGC 2403 positions.

The positions were chosen with periodic fields on the initial grid. The
stellar scale factors are deterministic sensitivity tests, not priors.
All accelerations in units of 1e-11 m/s^2. Input perturbations are explicit.
"""
import csv
import json
import os
from itertools import product
from pathlib import Path

import numpy as np

from rar_isoquad import Sphere, input_disc, points, test_axis, write


def read_baseline(tags,R,z):
    fields = {}
    with Path("isolated.csv").open() as f:
        for x in csv.DictReader(f):
            j,i,m = int(x["setting"]),float(x["h"]),float(x["ml"])
            k = 2*tags.index(x["tag"])+"PQ".index(x["position"])
            assert (float(x["R"]),float(x["z"])) == (R[k],z[k])
            key = (j,i,m,1.)
            if key not in fields:
                fields[key] = np.full((2,len(R)),np.nan)
            assert np.isnan(fields[key][:,k]).all()
            fields[key][:,k] = [x["NZ"],x["QZ"]]
    assert len(fields)==40 and np.isfinite(list(fields.values())).all()
    return fields


def score(fields,tags,z,idx,dm,common,mid):
    # For each mass-height realization, both points share the same disc.
    ks = [(h,m,f) for j,h,m,f in fields if j==idx and abs(f-1.)<=dm+.00001 and (mid or m!=.6)]
    records = []
    for i,tag in enumerate(tags):
        zp,zq = z[i*2:i*2+2]
        forces = np.array([fields[(idx,*k)][:,2*i:2*i+2] for k in ks])
        qp,qq = forces[:,1].T
        bp,bq = forces[:,0].T
        yp,yq = qp[:,None]-bp[None,:],qq[:,None]-bq[None,:]
        good = np.array([[(not common or q[2]==b[2]) and b[1]!=.6 for b in ks] for q in ks])
        margin = (zq*yp-zp*yq)/(zp+zq)
        assert np.all(np.isfinite(margin))
        w = np.unravel_index(np.argmin(np.where(good,margin,np.inf)),margin.shape)
        hq,mq,sq = ks[w[0]]
        hn,mn,sn = ks[w[1]]
        minimum = float(margin[w])
        assert abs(minimum-((qp[w[0]]-zp/zq*qq[w[0]])-(bp[w[1]]-zp/zq*bq[w[1]]))/(1+zp/zq)) < 1.e-13
        positive = min(yp[good].min(),yq[good].min())>0.
        floor = max(0.,np.min(1.-zp*yq[good]/(zq*yp[good]))) if positive and zp<zq else ""
        row = dict(setting=idx,star_range=dm,common_star=common,midpoint=mid,tag=tag,count=np.sum(good),
                   margin=minimum,absolute_bound=max(0.,minimum),fraction=floor,
                   lower_yp=yp[good].min(),lower_yq=yq[good].min(),hq=hq,mq=mq,sq=sq,
                   hn=hn,mn=mn,sn=sn,yp=yp[w],yq=yq[w])
        records.append(row)
    return records


def main():
    if not __debug__ or "SLURM_JOB_ID" not in os.environ:
        raise RuntimeError("Use a Slurm compute job with assertions")
    tags,R,z = points()
    fields = read_baseline(tags,R,z)
    make = input_disc()
    cfg = Path("provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/source_contract.json")
    height = json.loads(cfg.read_text())["stellar_scaleheight_kpc"]
    extra, picked = [], []
    for j in range(5):
        values = score(fields,tags,z,j,0,False,False)
        picked.extend(values)
        print("Baseline",j,[(v["tag"],round(v["margin"],7)) for v in values],flush=True)

    for j,lmax,nmu in [(3,256,384),(2,512,768),(5,1024,1280)]:
        S = Sphere(lmax,nmu,1024)
        if j==5:
            checks = test_axis(S,R,z)
            assert checks["flat"]<1.e-4 and checks["sheet_extra"]<.003
        for s,h,m in product((1.,.9,1.1,.8,1.2),(.1,.2,.4,.8),(.5,.6,.7)):
            key = (j,h,m,s)
            if key in fields or (j==5 and (s!=1. or m==.6)):
                continue
            bar = S.newton(make(h,m,star_height=s*height))
            extra_field = S.excess(bar)
            bz = S.force(bar,R,z)[1]
            qz = bz+S.force(extra_field,R,z)[1]
            assert np.isfinite(bz+qz).all() and np.all(bz>0.) and np.all(qz>0.)
            fields[key] = np.vstack((bz,qz))
            for i in range(len(R)):
                extra.append(dict(setting=j,h=h,ml=m,factor=s,height=height*s,tag=tags[i//2],
                                  position="PQ"[i%2],R=R[i],z=z[i],NZ=bz[i],QZ=qz[i]))
            print("Solved",j,s,h,m,flush=True)
        if j==5:
            picked.extend(score(fields,tags,z,j,0,False,False))
            continue
        for h,s in product((.1,.2,.4,.8),(1.,.9,1.1,.8,1.2)):
            a,b,c = (fields[j,h,m,s][0] for m in (.5,.6,.7))
            np.testing.assert_allclose(a+c,2*b,atol=2.e-11,rtol=0.)
        for width,common in [(0.,False),(.1,True),(.1,False),(.2,True),(.2,False)]:
            rows = score(fields,tags,z,j,width,common,True)
            picked.extend(rows)
            print("Stellar thickness",j,width,common,[(v["tag"],round(v["margin"],7)) for v in rows],flush=True)

    write("variation",extra)
    write("margins",picked)
    print("Rows",len(extra),len(picked))


if __name__ == "__main__":
    main()
