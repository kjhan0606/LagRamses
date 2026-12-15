"""Connect the scalar control to local vector and grid projections on identical rings."""
import csv
import numpy as np

with open("projection.csv") as f:
    disc={(int(s["mesh"]),s["weighting"]):s for s in csv.DictReader(f)
          if s["selection"]=="full_ring" and float(s["box_kpc"])==64}
with open("reference.csv") as f:
    ref={(int(s["n"]),s["map"]):s for s in csv.DictReader(f)}
if set(disc)!=set(ref) or len(ref)!=6:
    raise ValueError("Unmatched grids")
with open("chain.csv","x") as f:
    w=csv.writer(f,lineterminator="\n")
    w.writerow("mesh map simple_minus_empirical local_minus_simple grid_minus_local null_modes projection4 operator4 projection2 operator2 field_minus_grid field_minus_empirical".split())
    for tag in sorted(ref):
        r,s=ref[tag],disc[tag]
        e,b=float(r["empirical"]),float(r["simple"])
        v,g,u,p,c,q=[float(s[name+"_dex"]) for name in
                     ("local","grid_local","resolved","projected","centred","field")]
        np.testing.assert_allclose(q,float(r["qumond"]),rtol=0,atol=1e-12)
        for h in (p,c):
            np.testing.assert_allclose(sum([b-e,v-b,g-v,u-g,h-u,q-h]),float(r["Q_E"]),rtol=0,atol=1e-12)
        row=[b-e,v-b,g-v,u-g,p-u,q-p,c-u,q-c,q-g,q-e]
        if not np.isfinite(row).all():
            raise ValueError("Nonfinite split")
        w.writerow([*tag,*row])
        print(*tag,*(round(1000*x,4) for x in row))
