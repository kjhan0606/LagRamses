"""Match surviving stellar IDs to formation events within one native run."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np


def census(snapshot, logs, output):
    with h5py.File(snapshot, "r") as stream:
        p = stream["particles"]
        selected = (p["ptypep"][:] == 1) & (p["mass"][:] > 0)
        ids = p["identity"][:][selected]
        initial = p["mp0"][:][selected]
    if len(set(ids)) != len(ids) or np.any(ids <= 0) or not np.all(initial > 0):
        raise ValueError("Invalid live stellar inventory")
    stars = dict(zip(ids, initial))
    events = {}
    masks = set()
    for log in logs:
        rank = int(log.stem.split("_")[-1])
        with log.open() as f:
            for line in f:
                words = line.split()
                if words[:1] == ["RAR_BIRTH_MASK"]:
                    masks.add(" ".join(words[1:]))
                if words[:1] != ["RAR_STELLAR_BIRTH_V1"]:
                    continue
                step, level, cell, identity = map(int,words[1:5])
                if identity not in stars:
                    continue
                time, volume, mass, rho_before, rho_after, vx, vy, vz, energy = map(float,words[5:])
                if identity in events or not np.isfinite([time, volume, mass, rho_before, rho_after, vx, vy, vz, energy]).all():
                    raise ValueError("Duplicate or nonfinite birth record")
                np.testing.assert_allclose(mass,stars[identity],rtol=2.e-7,atol=0)
                events[identity] = dict(star_id=identity, rank=rank, step=step, birth_level=level,
                                        donor_local_cell=cell, birth_mass_code=mass)
    if events.keys() != stars.keys() or len(masks)!=1:
        raise ValueError("Missing birth events or inconsistent birth-mask records")
    with output.open("x") as f:
        writer=csv.DictWriter(f,fieldnames=["star_id","rank","step","birth_level","donor_local_cell","birth_mass_code"])
        writer.writeheader()
        writer.writerows(events[i] for i in sorted(events))
    return dict(snapshot=str(snapshot),positive_mass_stars=len(stars),matched=len(events),
                birth_mask=masks.pop(),birth_levels=sorted({v["birth_level"] for v in events.values()}))


if __name__=="__main__":
    file=Path(sys.argv[1])
    logs=[file.parent.parent/f"rank_{i}.log" for i in range(int(sys.argv[2]))]
    print(json.dumps(census(file,logs,Path(sys.argv[3])),indent=2))
