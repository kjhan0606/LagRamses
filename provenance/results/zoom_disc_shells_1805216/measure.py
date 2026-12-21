"""Count collisionless parent particles between adjacent observed radii at z=0."""
import csv
from collections import defaultdict
from itertools import pairwise
from pathlib import Path


def read(filename):
    with Path(filename).open() as stream:
        return list(csv.DictReader(stream))


def write(filename, rows):
    with Path(filename).open("x") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    geometry = read("run_geometry.csv")
    box, = {float(row["box_kpc_at_z0"]) for row in geometry}
    cap, = {int(row["configured_cap"]) for row in geometry}
    by_target = defaultdict(lambda: defaultdict(dict))
    for row in read("ring_counts.csv"):
        key = (int(row["group"]), row["anchor"])
        profile = by_target[key][row["center"]]
        radius = float(row["radius_kpc"])
        assert radius not in profile
        profile[radius] = int(row["parent_enclosed"])
    shells, summaries = [], []
    for (group,anchor), profiles in sorted(by_target.items()):
        assert len(profiles)==5
        radii, = {tuple(sorted(p)) for p in profiles.values()}
        counts = []
        for inner,outer in pairwise(radii):
            values = [p[outer]-p[inner] for p in profiles.values()]
            assert min(values)>=0
            count = sum(v>0 for v in values)
            row = dict(group=group,anchor=anchor,inner_kpc=inner,outer_kpc=outer,
                       minimum=min(values),maximum=max(values),centres_with_particles=count,
                       gap_exceeds_cap_diagonal=outer-inner>3**.5*box/2**cap)
            shells.append(row)
            counts.append(row)
        summaries.append(dict(group=group,anchor=anchor,shells=len(counts),
                              empty_all=sum(r["maximum"]==0 for r in counts),
                              centre_dependent=sum(0<r["centres_with_particles"]<5 for r in counts),
                              occupied_all=sum(r["minimum"]>0 for r in counts),
                              occupied_all_and_wide=sum(r["minimum"]>0 and r["gap_exceeds_cap_diagonal"] for r in counts)))
    assert len(summaries)==6
    write("shells.csv", shells)
    write("summary.csv", summaries)


if __name__=="__main__":
    main()
