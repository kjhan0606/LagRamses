"""Compare initial minus-z ancestry with the complete exterior label in the parent."""
import csv
import json
from pathlib import Path
import sys

import numpy as np


def read(p):
    return json.loads(p.read_text())


def compare(sphere_dir, sector_dir):
    sphere, sector = [read(p/"summary.json") for p in (sphere_dir,sector_dir)]
    ins, part = [read(p/"origin.json") for p in (sphere_dir,sector_dir)]
    assert part["sector"]=="-z" and sphere["steps"]==sector["steps"]==1448
    assert ins["centre"]==part["centre"]==[15,226,88] and ins["radius"]==part["radius"]==12
    np.testing.assert_allclose(ins["predicted_mass"],part["sphere_mass"],rtol=1e-12)
    np.testing.assert_allclose(sphere["a"],sector["a"],rtol=1e-12)
    ref_share=part["initial_mass"]["-z"]/sum(part["initial_mass"].values())
    actual, = [p for p in sector["sites"] if p["rank"]==2]
    previous, = [p for p in sphere["sites"] if p["rank"]==2]
    assert actual["xyz"]==previous["xyz"]==part["centre"]
    assert [r["radius_cells"] for r in actual["radii"]]==[0,2,4,12]
    out=[]
    for old,new in zip(previous["radii"],actual["radii"],strict=True):
        assert old["radius_cells"]==new["radius_cells"] and old["cells"]==new["cells"]
        # Treat summed separate tracer runs as a consistency check; keep residual signs.
        frac_old,frac_new = old["origin_fraction"],new["origin_fraction"]
        assert 0<=frac_old<1 and 0<=frac_new<=1
        m1,m2=old["gas_mass"],new["gas_mass"]
        required=(.90-frac_old)/(1-frac_old)
        ext_share=frac_new/(1-frac_old)
        out.append(dict(radius_cells=old["radius_cells"],gas_mass_rel_change=m2/m1-1,
                        origin_inside=frac_old,origin_minus_z=frac_new,origin_union=frac_old+frac_new,
                        origin_other_exterior=1-frac_old-frac_new,minus_z_share_of_exterior=ext_share,
                        initial_minus_z_share_of_exterior=ref_share,relative_to_initial=ext_share/ref_share,
                        required_exterior_share_for_90pct=required,
                        minus_z_fraction_of_own_initial_mass=new["captured_fraction"]))
    with Path("ancestry.csv").open("x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=out[0],lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    for row in out:
        if abs(row["gas_mass_rel_change"])>1e-4 or row["origin_other_exterior"] < -1e-4:
            raise ValueError("Aperture gas agreement or sector closure requires investigation")
    for data in (sphere,sector):
        assert data["max_mass_drift"] < 1e-8
        assert data["excess_mass_ratio"]+data["negative_mass_ratio"] < 1e-6


if __name__=="__main__":
    compare(*(Path(v) for v in sys.argv[1:]))
