"""Rank dwarf parent candidates before inspecting kinematics or internal shape."""
import csv
from collections import defaultdict
from itertools import combinations, product
import json
import math
from pathlib import Path
import sys


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path, rows, names=None):
    with path.open("x",newline="") as f:
        w = csv.DictWriter(f,fieldnames=names or list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def anchors(root, include_47=False):
    groups = defaultdict(dict)
    for r in read(root/"rar_zoom_mass_selection_20261203/photometric_mass_budget.csv"):
        if r["galaxy"] in ("DDO154","DDO52"):
            groups[r["galaxy"],r["anchor"]][float(r["stellar_offset_dex"]),float(r["concentration_offset_dex"])] = float(r["parent_m200c_msun"])
    for r in read(root/"ddo133_parent_screen_1755010/products/scenarios.csv"):
        groups["DDO133",r["light"]+"_"+r["ml"]][float(r["ds"]),float(r["dc"])] = float(r["m200c_msun"])
    assert len(groups)==11
    if include_47:
        for r in read(root/"ddo47_parent_1756650/products/scenarios.csv"):
            groups["DDO47","ml"+r["ml"]][float(r["ds"]),float(r["dc"])] = float(r["m200c"])
        assert len(groups)==14
    for key, grid in groups.items():
        assert set(grid)==set(product((-.15,0.,.15),(-.11,0.,.11)))
        yield key, (min(grid.values()),grid[0.,0.],max(grid.values()))


def rank(root, out, previous=None, include_47=False):
    meta = json.loads((out/"summary.json").read_text())
    catalogue = {int(r["group_id"]):r for r in read(out/"candidate_m200c.csv")}
    if previous:
        assert meta["particle_count"]==256**3
        old = {int(r["group_id"]):r for r in read(previous)}
        for gid,r in old.items():
            assert all(r[key]==catalogue[gid][key] for key in ("status","n200c_500_particle_flag","m200c_msun","r200c_mpc"))
        assert sum(r["n200c_500_particle_flag"]=="True" for r in catalogue.values())==830
        print("Matched historical profiles",len(old))
    selections = defaultdict(dict)
    ranges, overlap, short = [], [], []
    fields = ["galaxy","rank","group_id","parent_m200c_msun","min_nominal_target_msun","max_nominal_target_msun"]
    for (gal,anchor),(lo,mid,hi) in anchors(root, include_47):
        key = gal+"_"+anchor
        for floor in (100,500):
            pool = {}
            for gid,r in catalogue.items():
                if r["status"]!="measured_but_provisional" or min(float(r["n200c_equiv"]),int(r["hop_particles"]))<floor:
                    continue
                m = float(r["m200c_msun"])
                if lo<=m<=hi:
                    pool[gid]=m
            order = sorted(pool,key=lambda g:(abs(math.log10(pool[g]/mid)),g))[:12]
            selections[gal,floor][key] = (lo,mid,hi,set(pool),set(order))
            ranges.append(dict(target=key,floor=floor,low=lo,nominal=mid,high=hi,count=len(pool),
                               nearest_dex=abs(math.log10(pool[order[0]]/mid)) if order else ""))
            if floor==500 and len(order)>=3:
                for i,g in enumerate(order,1):
                    short.append(dict(zip(fields,[key,i,g,pool[g],mid,mid])))
    for (gal,floor),scenarios in selections.items():
        for a,b in combinations(scenarios,2):
            l,m,h,p,s = scenarios[a]
            L,M,H,P,S = scenarios[b]
            overlap.append(dict(galaxy=gal,floor=floor,a=a,b=b,offset_dex=abs(math.log10(M/m)),
                                intervals_intersect=max(l,L)<=min(h,H),common=len(p&P),shared_top12=len(s&S)))
        shared = set.intersection(*(v[3] for v in scenarios.values()))
        lo,hi = max(v[0] for v in scenarios.values()),min(v[2] for v in scenarios.values())
        print(gal,floor,"common_interval",lo<=hi,"common_groups",len(shared))
        if floor==500 and len(shared)>=3:
            nom = [v[1] for v in scenarios.values()]
            middle = math.sqrt(min(nom)*max(nom))
            mass = {g:float(catalogue[g]["m200c_msun"]) for g in shared}
            for i,g in enumerate(sorted(shared,key=lambda g:(abs(math.log10(mass[g]/middle)),g))[:12],1):
                short.append(dict(zip(fields,[gal,i,g,mass[g],min(nom),max(nom)])))
    write(out/"ranges.csv",ranges)
    write(out/"overlap.csv",overlap)
    write(out/"shortlist.csv",short,fields)


if __name__=="__main__":
    rank(Path(__file__).resolve().parents[1]/"results",*map(Path,sys.argv[1:]))
