"""Independent summation of the aperture tests in decimal arithmetic."""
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
        raise ValueError("Need assertions")
    getcontext().prec = 44
    table = defaultdict(list)
    for v in read("windows"):
        key = (v["setting"],v["tag"],v["width"],v["order"])
        table[key].append([D(v[h]) for h in ("factor","h","ml","BP","BQ","TP","TQ")])
    precision = {(v["setting"],v["tag"],D(v["star_range"])):v for v in read("precision")
                 if v["common_star"]=="False" and v["midpoint"]=="True"}
    selected = {}
    count = 0
    for v in read("bounds"):
        w = D(v["width"])
        key = v["setting"],v["tag"],v["width"],v["order"]
        rp,rq,zp,zq = [D(v[k]) for k in ("RP","RQ","zP","zQ")]
        threshold = (((zq+w/2)**2-(zp+w/2)**2)/((rp-w/2)**2-(rq-w/2)**2)).sqrt()
        assert abs(threshold-D(v["q_sufficient"]))<D("2e-14")
        assert len(table[key])==60
        arr = [r for r in table[key] if v["stars"]=="True" or r[0]==1]
        ans = []
        for q,n in product(arr,repeat=2):
            if n[2]==D(".6"):
                continue
            # Express both moments in Y/z before subtraction.
            kp = q[5]/zp-n[3]/zp
            kq = q[6]/zq-n[4]/zq
            assert kp>0. and kq>0.
            err = (kp-kq)/(1/zp+1/zq)
            rel = (kp-kq)/(q[5]/zp+q[6]/zq)
            ans.append((err,max(D(0),rel*100),max(D(0),1-kq/kp)))
        assert len(ans)==int(v["choices"])
        count += len(ans)
        vals = tuple(map(min,zip(*ans)))
        for x,y in zip(vals,("signed","precision_pct","fraction")):
            assert abs(x-D(v[y]))<D("2e-12")
        if not w:
            a = precision[v["setting"],v["tag"], D(".2") if v["stars"]=="True" else D(0)]
            for x,y in zip(vals,("minimum","relative_percent","fraction")):
                assert abs(x-D(a[y]))<D("2e-11")
        selected[key+(v["stars"],)] = vals
    assert len(selected)==112
    comparisons = []
    for t,w in product(("old","0.3","0.4","0.6"),("0.0","0.25","0.5")):
        order = "1" if w=="0.0" else "32"
        def values(num,level="2",stars="True"):
            return selected[level,t,w,num,stars]
        b = values(order)
        error = lambda x,y: [float(abs(e-f)) for e,f in zip(x,y)]
        mesh = error(b,values(order,"3"))
        quad = error(b,values("16" if w!="0.0" else "1"))
        print(t,w,"absolute/relative%/fraction",list(map(float,b)),"angular change",mesh,"quadrature change",quad)
        comparisons.append([t,w,*map(float,b),*mesh,*quad])
    with Path("check.csv").open("x") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow("tag width absolute relative_pct fraction L_abs L_pct L_f quad_abs quad_pct quad_f".split())
        writer.writerows(comparisons)
    print("Reconstructed",len(selected),"cases from",count,"pairs")


if __name__=="__main__":
    main()
