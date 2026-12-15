"""Independent feasibility check in the unscaled stellar mass-to-light ratio."""
import csv
from pathlib import Path

import numpy as np

from eso_pair_sources import RADII, RAYS, CONFIGS, TARGETS
from ddo52_fixed_field import write_csv

RESULTS = Path(__file__).resolve().parents[1]/"results"


def feasible(g,s,tol,lo=0.,hi=np.inf):
    # g + 2 * M/L * s >= 0 and the two linear ratio inequalities.
    def terms(x):
        if tol is None:
            return x
        return np.stack([x,10**tol*np.flip(x,axis=-2)-x])
    a,b = terms(g),terms(2*s)
    if ((b==0)&(a<0)).any():
        return False
    left = max(lo,np.max(-a[b>0]/b[b>0],initial=-np.inf))
    right = min(hi,np.min(-a[b<0]/b[b<0],initial=np.inf))
    return bool(left<=right)


def analyse(g,s,lo,hi):
    ok = feasible(g,s,None,lo,hi)
    result = dict(nonnegative=ok,pass_003=feasible(g,s,.03,lo,hi),
                  pass_005=feasible(g,s,.05,lo,hi),bound_dex=None)
    if ok and feasible(g,s,12.,lo,hi):
        low,high = 0.,12.
        for _ in range(47):
            mid = (low+high)/2
            if feasible(g,s,mid,lo,hi):
                high = mid
            else:
                low = mid
        result["bound_dex"] = low
    return result


def run():
    output = Path("products")
    output.mkdir()
    rows,witnesses = [],[]
    for tag in ("ml_1751907","fine_1751940"):
        folder = RESULTS/f"eso_pair_{tag}"/"products"
        with (folder/"limits.csv").open() as stream:
            source = list(csv.DictReader(stream))
        with np.load(folder/"components.npz") as z:
            for r in source:
                if (r["covered"],r["origin"],r["map"])!=("True","p3","both"):
                    continue
                label = r["galaxy"]
                if label not in TARGETS:
                    raise ValueError("Unknown galaxy")
                mid, = np.flatnonzero(RADII==int(r["middle_arcsec"]))
                rings = mid+np.array([-2,0,2])
                def extract(field):
                    return np.stack([z[f"{label}_p3_{config}_{field}"] for config in CONFIGS])
                if not extract("paired")[:,rings].all():
                    raise ValueError("Missing tracer")
                gas,stars = [extract(n)[:,:,rings] for n in ("gas","stars")]
                base = dict(galaxy=label,mesh=r["mesh"],middle_arcsec=r["middle_arcsec"])
                for frame,sl in (("raw",slice(1)),("relative",slice(1,2)),("both",slice(2))):
                    for key,lo,hi,col in (("all",0.,np.inf,"relaxed_min_dex"),
                                           ("restricted",.3,.7,"relaxed_03_to_07_dex")):
                        result = analyse(gas[:,sl],stars[:,sl],lo,hi)
                        rows.append(dict(**base,frame=frame,range_ml=key,**result))
                        if frame=="both":
                            if r[col]:
                                np.testing.assert_allclose(result["bound_dex"],float(r[col]),atol=1e-10,rtol=0)
                            elif result["bound_dex"] is not None:
                                raise ArithmeticError("Unexpected finite solution")
                            if key=="all":
                                for suffix in ("003","005"):
                                    if result["pass_"+suffix]!=(r["allowed_"+suffix]=="True"):
                                        raise ArithmeticError("Inconsistent threshold result")
                a,b = gas+.6*stars,gas+1.4*stars
                for c,f,k,side,j in np.argwhere(np.maximum(a,b)<0):
                    index = (c,f,k,side,j)
                    witnesses.append(dict(**base,map=CONFIGS[c],frame=("raw","relative")[f],
                        radius_arcsec=RADII[rings[k]],azimuth_deg=RAYS[side,j]*360./64,
                        gas_ms2=gas[index],stellar_05_ms2=stars[index],
                        total_03_ms2=a[index],total_07_ms2=b[index]))
    if len(rows)!=108:
        raise ArithmeticError("Wrong number of covered cases")
    write_csv(output/"frames.csv",rows)
    if witnesses:
        write_csv(output/"outward.csv",witnesses)
    for row in rows:
        if row["pass_005"] or not row["nonnegative"]:
            print(row,flush=True)


if __name__=="__main__":
    run()
