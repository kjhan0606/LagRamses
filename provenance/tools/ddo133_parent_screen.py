"""DDO 133 photometric mass scenarios for choosing a dwarf parent volume."""
from itertools import product
from pathlib import Path
import sys

import numpy as np
from rar_zoom_mass_selection import (read_rows, read_json, halo_parameters, write_table,
                                    convert_200c_profile, RESULTS, sha256)


def main(base, out):
    ref = read_json(RESULTS/"rar_zoom_mass_selection_20261203/parent.json")
    so = base/"lcdm_z0_so_m200_1271672"
    for p in (so/"summary.json", so/"candidate_m200c.csv"):
        assert sha256(p) == ref["input_sha256"][p.name]
    parent = read_json(so/"summary.json")
    masses = np.array([float(r["m200c_msun"]) for r in read_rows(so/"candidate_m200c.csv")
                       if r["status"] == "measured_but_provisional" and r["n200c_500_particle_flag"].lower()=="true"])
    assert masses.size == ref["eligible_groups"] and masses.min() == ref["eligible_m200c_min_msun"]
    rows, summary = [], []
    light = {}
    for task in (5,1,9):
        phot = read_rows(RESULTS/f"ddo133_mass_1753409/{task}/products/checks.csv")
        for mode in ("extended","cut"):
            data = [r for r in phot if r["light"]==mode]
            assert len(data)==6 and all(r["origin"]=="p3" and r["pa"]=="20" for r in data)
            ml = float(data[0]["ml"])
            star = float(data[0]["stellar_msun"])
            np.testing.assert_allclose([float(r["stellar_msun"]) for r in data], star, rtol=1e-10)
            np.testing.assert_allclose(star/ml, light.setdefault(mode,star/ml))
            trials = []
            for ds,dc in product((-.15,0.,.15),(-.11,0.,.11)):
                m,r,c = halo_parameters(star,ds,dc)
                match,radius = convert_200c_profile(m,r,c,parent["parent_h0_km_s_mpc"])
                n = match/parent["particle_mass_msun"]
                trials.append(match)
                if ds == dc == 0:
                    nominal = match
                rows.append(dict(light=mode,ml=ml,stellar_msun=star,ds=ds,dc=dc,m200c_msun=match,
                                 r200c_kpc=radius,n256=n,n512=8*n,n12=n*8**4,n13=n*8**5))
            lo, hi = min(trials), max(trials)
            nmin = lo/parent["particle_mass_msun"]
            summary.append(dict(light=mode,ml=ml,lo=lo,nominal=nominal,hi=hi,
                                available256=sum((masses>=lo)&(masses<=hi)),
                                min_n512=8*nmin,min_n12=nmin*8**4,min_n13=nmin*8**5))
    out.mkdir()
    write_table(out/"scenarios.csv",rows)
    write_table(out/"summary.csv",summary)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
