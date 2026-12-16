"""Reconstruct all isolated two-point results using decimal force tables.

Compare absolute errors, errors relative to total restoring accelerations
and thin-component fractions. No data errors or statistical errors enter.
"""
import csv
from collections import defaultdict
from decimal import Decimal as D, getcontext
from itertools import product
from pathlib import Path


def read(name):
    with Path(name+".csv").open() as f:
        return list(csv.DictReader(f))


def main():
    if not __debug__:
        raise ValueError("Enable assertions")
    getcontext().prec = 44
    fixed = {("old" if r["selection"]=="previous" else r["floor"]):r for r in read("selected")
             if r["gas"]=="independent" and r["selection"] in ("coarse","previous")}
    profiles = defaultdict(dict)
    for r in read("isolated")+read("variation"):
        key = (r["setting"],r["tag"])
        star = D(r.get("factor","1"))
        h = (D(r["h"]),D(r["ml"]),star)
        prior = fixed[key[1]]
        pos = r["position"]
        assert r["R"]==prior["R"+pos] and r["z"]==prior["z"+pos]
        value = profiles[key].setdefault(h,{})
        assert pos not in value
        value[pos] = D(r["QZ"]),D(r["NZ"])
    assert len(profiles)==54
    results = []
    for r in read("margins"):
        key = (r["setting"],r["tag"])
        ref = fixed[key[1]]
        zp,zq = D(ref["zP"]),D(ref["zQ"])
        rp,rq = D(ref["RP"]),D(ref["RQ"])
        assert rp>rq and 0<zp<=zq
        assert D(ref["floor"])**2*(rp*rp-rq*rq)>=zq*zq-zp*zp
        delta,shared,midpoint = D(r["star_range"]),r["common_star"]=="True",r["midpoint"]=="True"
        selected = {k:v for k,v in profiles[key].items() if abs(k[2]-1)<=delta}
        vals = []
        for (a,q),(b,n) in product(selected.items(),repeat=2):
            if (not midpoint and a[1]==D(".6")) or b[1]==D(".6") or (shared and a[2]!=b[2]):
                continue
            vp,vq = q["P"][0],q["Q"][0]
            yp,yq = vp-n["P"][1],vq-n["Q"][1]
            d = zq*yp-zp*yq
            eps = d/(zq*vp+zp*vq)
            # Both total forces may move towards each other by eps of
            # the respective prediction. The order is then saturated.
            assert abs(zq*(yp-eps*vp)-zp*(yq+eps*vq))<D('1e-37')
            vals.append((d/(zq+zp),yp,yq,eps,d/(zq*yp) if yp>0 else D(-1),a,b))
        assert len(vals)==int(r["count"])
        v = min(vals)
        for j,field in enumerate(("margin","lower_yp","lower_yq")):
            assert abs(min(x[j] for x in vals)-D(r[field]))<D("5e-14")
        if r["fraction"]:
            assert abs(max(D(0),min(x[4] for x in vals))-D(r["fraction"]))<D("5e-14")
        frac = min(vals,key=lambda x:x[3])
        row = dict(setting=key[0],tag=key[1],midpoint=midpoint,common_star=shared,star_range=delta,
                   cases=len(vals),minimum=float(v[0]),relative_percent=float(100*max(D(0),frac[3])),
                   fraction=r["fraction"],hq=frac[5][0],mq=frac[5][1],sq=frac[5][2],
                   hn=frac[6][0],mn=frac[6][1],sn=frac[6][2])
        results.append(row)
    assert len(results)==144
    with Path("precision.csv").open("x") as f:
        writer = csv.DictWriter(f,fieldnames=list(results[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    for row in results:
        if row["tag"] in ("0.25","0.3","0.4","0.6","1.0") and row["setting"] in ("2","5"):
            print(*[row[k] for k in ("setting","tag","midpoint","common_star","star_range","minimum",
                                     "relative_percent","fraction")])
    print("Reconstructed",len(results),"minima from",sum(row["cases"] for row in results),"disc pairs")


if __name__=="__main__":
    main()
