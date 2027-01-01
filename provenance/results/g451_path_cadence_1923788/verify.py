"""Check volume counts and RMS identities for the intermediate-output test."""
import json
from pathlib import Path
import math

assert __debug__
report=json.loads(Path("cadence.json").read_text())
stages=report["stages"]
assert stages in (["resume","extend","step621"],["extend","step621","z39"])
n=report["common_centres"]
k=report["common_paths"]
assert 0<k<=n<=4096*report["complete_parents"]
a,b=(report["usable_paths"][m] for m in "lq")
assert a+b-n<=k<=min(a,b)<=max(a,b)<=n
print("common paths",k,"fraction",k/n)
zones=report["zones"]
for l,q in zip(report["aexp"]["l"],report["aexp"]["q"],strict=True):
    assert math.isclose(l,q,rel_tol=1.e-11)
for m in "lq":
    a,b,c=report["aexp"][m]
    assert 0<a<b<c
    print(m,"z",*[1/t-1 for t in (a,b,c)],"weight",math.log(b/a)/math.log(c/a))
    whole=zones["all"][m]
    assert whole["count"]==k
    for part in ("all","inner","outer"):
        r=zones[part][m]
        size=r["count"]
        assert size==zones[part]["q"]["count"]>0
        both=r["opposite_fixed_both_cadences"]
        assert 0<=r["opposite_fixed_both_cadences_and_integrals"]<=both<=size
        sub=[r[w] for w in ("two_outputs","three_outputs")]
        for row in sub:
            assert 0<=row["physical_density_gain"]<=row["relative_density_gain"]<=size
            assert (row["peak_physical_ratio"]>1)==(row["physical_density_gain"]>0)
            assert both<=row["opposite_fixed"]<=size
            assert abs(row["mean_residual"])<=row["rms_continuity_residual"]+1.e-15
            assert row["rms_continuity_residual"]<=row["rms_integral"]+row["rms_log_change"]+1.e-15
        for quantity,difference in [("rms_integral","rms_integral_difference"),
                                    ("rms_log_change","rms_log_change_difference")]:
            lo,hi=sorted(t[quantity] for t in sub)
            assert hi-lo-1.e-14<=r[difference]<=hi+lo+1.e-14
        print(part,"changes of sign",r["reversed_material_sign"]/size,
              "opposite with both integrals",r["opposite_fixed_both_cadences_and_integrals"]/size,
              "RMS residuals relative to signal",
              *[t["rms_continuity_residual"]/t["rms_log_change"] for t in sub])
    for key in ("","three_outputs","two_outputs"):
        total,inner,outer=(zones[z][m] for z in ("all","inner","outer"))
        ni,no=inner["count"],outer["count"]
        if key:
            total,inner,outer=(t[key] for t in (total,inner,outer))
        for field,v in total.items():
            if type(v) is int:
                assert v==inner[field]+outer[field]
            elif "rms" in field or field=="mean_residual":
                p=1 if field=="mean_residual" else 2
                assert math.isclose(v**p,(ni*inner[field]**p+no*outer[field]**p)/k,
                                    rel_tol=1.e-10,abs_tol=1.e-18)
