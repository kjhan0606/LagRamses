"""Compare initial mass on disjoint zoom leaves to gas at the common z~9 position."""
from pathlib import Path
import argparse
import csv
import json

import numpy as np


def read(path):
    return json.loads(path.read_text())


def write(path, rows):
    with path.open("x", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def partition_bound(mass, marked, inside_supply, outside_supply):
    if not 0 <= marked <= mass:
        raise ValueError("Unphysical aperture tracer mass")
    return (min(marked, inside_supply) + min(mass-marked, outside_supply))/mass


def main(inputs, tagged):
    assert partition_bound(10, 7, 2, 0) == .2
    assert partition_bound(10, 7, 10, 1) == .8
    assert partition_bound(10, 0, 12, 0) == 0
    ic = read(inputs/"peak_ellipsoid_fields_1800634/summary.json")
    peak = read(inputs/"peak_z9_supply_1797755/summary.json")
    site, = [t for t in peak["centres"] if t["rank"] == 2]
    assert site["xyz"] == [15,226,88]
    with np.load(inputs/"peak_z9_peaks_1798823/catalogue.npz", allow_pickle=False) as data:
        index, = np.flatnonzero(np.all(data["q_xyz"] == site["xyz"], axis=1))
        rho = {b:data[f"q_at_{b}"][:,index,0] for b in ("q","l")}
    # These are each model's baryon mass in units of one cosmic-mean L8 gas cell.
    levels = ic["levels"]
    for level in (12,13,14):
        assert levels[str(level)]["wide"] == levels[str(level)]["box"]
    assert ic["regions"]["wide"]["volume"] == 7153
    assert ic["regions"]["source"]["volume"] == 50
    assert levels["14"]["source"]["cells"] == 50*64**3
    rows, costs, provenance = [], [], []
    for b in ("q","l"):
        np.testing.assert_allclose(ic["regions"]["box"][b],1,atol=1e-11,rtol=0)
        if tagged:
            origin, initial, epoch = [read(Path(b)/(f+".json")) for f in ("summary","origin","epoch")]
            assert origin["branch"] == initial["branch"] == b
            assert initial["centre"] == site["xyz"] and initial["count"] == 7153
            np.testing.assert_allclose(epoch["aexp"],.10003091600664463,rtol=1e-10)
            meta, = [t for t in origin["sites"] if t["rank"] == 2]
            assert meta["xyz"] == site["xyz"]
            # Recover this branch's box baryon mass from its IC integral.
            initial_mean = initial["predicted_mass"]*256**3/(initial["mean_density"]*initial["count"])
            box_mass = epoch["saved"]["gas_mass_code"]
            np.testing.assert_allclose(box_mass,initial_mean,rtol=3e-6)
            om = .0493017 if b=="q" else .315
            np.testing.assert_allclose(box_mass,.0493017/om,rtol=2e-6)
        for j,r in enumerate((2,4)):
            gas = rho[b][j] * (33,257)[j]
            if b=="q":
                np.testing.assert_allclose(gas,site["radii"][j]["gas_mass_parent_cells"],rtol=1e-10)
            if tagged:
                aperture, = [t for t in meta["radii"] if t["radius_cells"]==r]
                np.testing.assert_allclose(aperture["gas_mass"]*256**3/box_mass,gas,rtol=3e-6)
                p = aperture["origin_fraction"]
                assert aperture["outside_bounds_mass"] < 1e-6
                provenance.append(dict(model=b,radius_cells=r,origin_fraction=p,
                                       tag_box_capture=aperture["captured_fraction"],
                                       gas_parent_mean_cells=gas))
            for cut in (14,13,12,11):
                leaves = [levels[str(l)] for l in range(cut,15)]
                supply = sum(t["box"][b] for t in leaves)
                inner = sum(t["wide"][b] for t in leaves)
                assert 0 <= inner <= supply
                cap = min(1.,supply/gas)
                row=dict(model=b,radius_cells=r,min_initial_level=cut,
                         endpoint_mean_cells=gas,initial_mean_cells=supply,
                         inside_tag_mean_cells=inner,max_fraction_from_budget=cap)
                if tagged:
                    row["max_fraction_with_tag"] = partition_bound(gas,p*gas,inner,supply-inner)
                    assert row["max_fraction_with_tag"] <= cap + 1e-12
                rows.append(row)
            exact = levels["14"]["source"][b]
            for l in (11,12,13,14):
                costs.append(dict(model=b,radius_cells=r,level=l,source50_max_fraction=min(1.,exact/gas),
                                  mean_mass_elements_for_90pct=.9*gas*8**(l-8),
                                  mean_mass_elements_for_all=gas*8**(l-8)))
    write(Path("capacity.csv"), rows)
    write(Path("mass_elements.csv"),costs)
    if tagged:
        write(Path("tracer.csv"), provenance)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("inputs",type=Path)
    parser.add_argument("--tagged",action="store_true")
    args = parser.parse_args()
    main(args.inputs,args.tagged)
