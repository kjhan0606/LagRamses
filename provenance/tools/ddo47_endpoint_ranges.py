"""Projected circular-speed increments between the DDO 47 endpoint rings."""
from itertools import product
from math import isclose, radians, sin
from pathlib import Path

from ddo47_fixed_halo_mesh import read, write


def compare(label, sample):
    q = [(row["q"], row["case"]) for row in sample]
    h = [(row["halo"], row["case"]) for row in sample]
    qmin, qmax = min(q)[0], max(q)[0]
    hmin, hmax = min(h)[0], max(h)[0]
    paired = [qq[0]-hh[0] for qq, hh in zip(q, h)]
    diff, qcase, hcase = min((abs(x-y), xc, yc) for (x, xc), (y, yc) in product(q, h))
    return dict(selection=label, configurations=len(sample), q_min=qmin, q_max=qmax,
                halo_min=hmin, halo_max=hmax, paired_min=min(paired), paired_max=max(paired),
                interval_gap=max(0., qmin-hmax, hmin-qmax), closest_sampled_difference=diff,
                closest_q_case=qcase, closest_halo_case=hcase)


def main():
    rings = {}
    for path in sorted(Path(".").glob("central_*.csv")):
        for row in read(path):
            key = float(row["inc"]), row["map"], int(row["cells"]), float(row["ml"])
            angle = int(row["arcsec"])
            pair = float(row["vq"]), float(row["vhalo"])
            old = rings.setdefault(key, {}).setdefault(angle, pair)
            assert all(isclose(a, b, rel_tol=1e-8) for a,b in zip(old, pair))
    samples = []
    for (inc, gas, cells, ml), curve in sorted(rings.items()):
        assert sorted(curve) == list(range(120,211,15))
        q, h = [(end-start)*sin(radians(inc)) for start,end in zip(curve[120],curve[210])]
        samples.append(dict(case=f"{inc:g}deg_{gas}_{cells}_ml{ml:g}", q=q, halo=h,
                            inc=inc, gas=gas, cells=cells, ml=ml))
    results = []
    for inc in (30.,37.4,55.):
        for cells in (256,512):
            subset = [r for r in samples if r["inc"] == inc and r["cells"] == cells]
            assert len(subset) == (6 if cells==256 or inc==37.4 else 2)
            results.append(compare(f"central_NFW_{inc:g}deg_{cells}", subset))
    coarse = [r for r in samples if r["cells"]==256]
    assert len(coarse)==18
    results.append(compare("central_NFW_all_inclinations_256",coarse))
    write("increments.csv", samples)
    profiles = {}
    for row in read("wide.csv"):
        if float(row["inc"])!=37.4 or row["fit"]!="all":
            continue
        assert float(row["ml"])==1 and int(row["cells"])==512
        radius=float(row["r"])
        case=row["model"],row["map"]
        curve=profiles.setdefault(case,{})
        assert radius not in curve
        curve[radius]=float(row["vq"]),float(row["vh"])
    for model in ("NFW","size","free"):
        sample = []
        for gas in ("NA","R"):
            curve = profiles[model,gas]
            assert len(curve)==7 and isclose(min(curve),3.02523737,rel_tol=1e-8)
            assert isclose(max(curve),5.29416540,rel_tol=1e-8)
            q,h=[(b-a)*sin(radians(37.4)) for a,b in zip(curve[min(curve)],curve[max(curve)])]
            ref, = [r for r in samples if r["inc"]==37.4 and r["gas"]==gas and r["cells"]==512 and r["ml"]==1]
            assert isclose(q,ref["q"],rel_tol=1e-8)
            sample.append(dict(case=gas,q=q,halo=h))
        results.append(compare(f"wide_{model}_37.4deg_512_ml1",sample))
    write("ranges.csv",results)


if __name__=="__main__":
    main()
