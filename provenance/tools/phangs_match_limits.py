"""Minimum baryonic acceleration mismatch attainable with two disjoint radius pairs."""
from itertools import combinations
from pathlib import Path

import numpy as np

from phangs_ring_screen import annular_profile, check_kernel, force_pairs, projected_half_gap
from vla_angst_metadata import read_csv, write_csv


def limits(host, profile, reference):
    r, sigma, targets = annular_profile(profile)
    name = host["galaxy"]
    assert len(r) == int(reference[0]["n_contiguous"])
    assert len(targets) == int(reference[0]["n_eligible"])
    rows = []
    if int(reference[0]["n_geometric"]) == 0:
        assert int(reference[6]["n_geometric"]) == 0
        return rows
    _, pairs = force_pairs(r, sigma, targets)
    resolution = projected_half_gap(host)
    records = []
    for (i,j,nom1,box1), (k,l,nom2,box2) in combinations(pairs, 2):
        if len({i,j,k,l}) < 4:
            continue
        radii = tuple(r[targets[[i,j,k,l]]])
        beam = min(np.diff(sorted(radii)))*resolution
        records.append((radii,beam,max(nom1,nom2),max(box1,box2)))
    for cut in (0,3,6):
        available = [v for v in records if v[1] >= cut]
        if cut in reference:
            old = reference[cut]
            assert len(available) == int(old["n_geometric"])
            for idx, key in ((2,"n_nominal"),(3,"n_robust")):
                assert sum(v[idx] <= .03 for v in available) == int(old[key])
        if not available:
            continue
        for idx, kind in ((2,"nominal"), (3,"mass_box")):
            radii,beam,nominal,worst = min(available,key=lambda v:(v[idx],-v[1],v[0]))
            assert worst >= nominal
            rows.append(dict(galaxy=name,circular_beam_arcsec=cut,criterion=kind,
                             n_configurations=len(available),min_mismatch_dex=(nominal if idx==2 else worst),
                             nominal_dex=nominal,mass_box_dex=worst,beam_limit_arcsec=beam,
                             **dict(zip("abcd",radii))))
    return rows


if __name__ == "__main__":
    check_kernel()
    root = Path(".")
    hosts = read_csv(root/"sources.csv")
    profiles = read_csv(root/"annuli.csv")
    refs = {n:{r["galaxy"]:r for r in read_csv(root/f"counts_{n}.csv")} for n in (0,6)}
    assert len(hosts)==len(refs[0])==len(refs[6])==80
    result = []
    for host in hosts:
        name = host["galaxy"]
        selected = [r for r in profiles if r["galaxy"]==name]
        assert len(selected) == int(host["n_annuli"])
        result.extend(limits(host, selected, {n:d[name] for n,d in refs.items()}))
    write_csv(root/"limits.csv",result)
