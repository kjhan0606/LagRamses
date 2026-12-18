"""Register the reference-amplitude pair to the existing compact L14 pilot."""
from configparser import ConfigParser
from pathlib import Path
import json
import sys

import numpy as np


def config(path):
    cfg = ConfigParser(interpolation=None)
    cfg.optionxform = str
    assert cfg.read(path)
    return cfg


def prepare():
    for b in "ql":
        path = Path(b, "work/music.conf")
        cfg = config("prior/"+str(path))
        parent = config("parent/"+str(path))
        assert cfg["cosmology"] == parent["cosmology"]
        assert cfg.getint("setup","levelmax")==14
        assert cfg.getint("setup","levelmin")==8
        assert not cfg.getboolean("random","restart")
        assert cfg["random"]["seed[8]"]=="../../parent/wnoise_0008.bin"
        for k in ("force_pnorm","vfact_scale"):
            cfg["setup"][k] = parent["setup"][k]
        with path.open("x") as f:
            cfg.write(f)


def check():
    from qumond_peak_zoom_registration import cube
    old, new = [json.loads(Path(p,"summary.json").read_text()) for p in ("prior",".")]
    for k in ("site","original_xyz","shift_xyz","shifted_box","radius_parent_cells"):
        assert new[k]==old[k]
    factors = json.loads(Path("parent/comparison.json").read_text())
    rows = {}
    for lev in range(8,15):
        a, b = [obj["levels"][str(lev)] for obj in (old,new)]
        for k in ("shape","marked","local_xyz"):
            assert a[k]==b[k]
        for branch in "ql":
            root = Path(branch,"ics",f"level_{lev:03d}")
            for name in b[branch]:
                p = root/name
                x,h = cube(Path("prior")/p)
                y,g = cube(p)
                assert h==g
                f = factors[branch+"/"+name]["expected"]
                x = x.astype(float)
                y = y.astype(float)
                err = np.linalg.norm(y-f*x)/np.linalg.norm(y)
                assert err < 1e-6, (p,err)
                rows[str(p)] = dict(factor=f,error=err)
                del x,y
    assert len(rows)==98
    print(json.dumps(rows,indent=2,allow_nan=False))


if __name__=="__main__":
    {"prepare":prepare,"check":check}[sys.argv[1]]()
