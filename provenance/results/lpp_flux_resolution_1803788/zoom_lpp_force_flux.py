"""Repeat the fixed-baryon force comparison at the registered l_PP aperture."""
import json
from pathlib import Path
import sys

import numpy as np

from zoom_force_flux import compare_sites
from zoom_initial_flux import predict


def run(n, q, step, output, level=14):
    site = json.loads(Path("site.json").read_text())
    if site["site"] != "l_PP" or site["original_xyz"] != [210, 232, 191]:
        raise ValueError("Unexpected parent site")
    centre = (np.array(site["original_xyz"]) + site["shift_xyz"]) % 256
    np.testing.assert_allclose((centre+.5)/256, site["shifted_box"], rtol=0, atol=0)
    offsets = np.indices((5,5,5)).reshape(3,-1).T - 2
    cells = (centre + offsets[(offsets**2).sum(axis=1) <= 4]) % 256
    info = (q/f"output_{output}/info_{output}.txt").read_text().splitlines()
    h = {k.strip():float(v) for k,v in (r.split("=",1) for r in info if "=" in r)
         if k.strip() in ("omega_m","omega_l","omega_k","H0","aexp")}
    cosmo = tuple(h[k] for k in ("omega_m","omega_l","omega_k","H0","aexp"))
    ref = json.loads(Path(f"first_site_{step}.json").read_text())
    np.testing.assert_allclose(h["aexp"],ref["aexp"],rtol=1e-12,atol=0)
    pred, _, _ = predict(n,cells,100.,cosmo,level)
    return compare_sites(n,q,ref["aexp"],cells,pred,step,output,level)


if __name__ == "__main__":
    n,q,step,output,*levels = sys.argv[1:]
    level = int(levels[0]) if levels else 14
    print(json.dumps(run(Path(n),Path(q),int(step),output,level),indent=2,allow_nan=False))
