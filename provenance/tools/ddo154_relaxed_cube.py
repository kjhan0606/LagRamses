"""Project relaxed and initial wave fields through the DDO 154 H I beams."""
import argparse
import csv
from pathlib import Path

import numpy as np

from ddo154_evolved_cube import project_curves
from ddo154_soliton_cube import MODELS, run

EXTRAS = (("disk_seed","flattened","seed"),("disk_relaxed","flattened","relaxed"),
          ("sphere_seed","spherical","seed"),("sphere_relaxed","spherical","relaxed"))


def profiles(root,method):
    with (root/"wave_relax_rings.csv").open() as f:
        rows = list(csv.DictReader(f))
    series = []
    for name,model,state in EXTRAS:
        selected = [row for row in rows if row["model"]==model and row["state"]==state]
        values = np.array([[float(row[k]) for k in ("radius_kpc","nfw_speed_kms","circular_speed_kms")]
                           for row in selected]).T
        series.append((name,values))
    return project_curves(root,method,series)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("maps",type=Path)
    p.add_argument("--interpolation",choices=("linear","pchip"),required=True)
    args=p.parse_args()
    run(args.maps,24,profile_set=profiles(Path.cwd(),args.interpolation),
        models=(*MODELS,*(item[0] for item in EXTRAS)),contrast=("disk_relaxed","disk_seed"))
