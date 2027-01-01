"""Elapsed proper times in two zoom backgrounds, at matched expansion factors."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from ramses_snapshot_units import M_PER_KPC


def read_info(path):
    values={}
    for line in path.read_text().splitlines():
        key, sep, raw=line.partition("=")
        if sep and key.strip() in ("aexp","H0","omega_m","omega_l","omega_k","nstep_coarse"):
            values[key.strip()]=float(raw.replace("D","E"))
    return values


def elapsed_myr(a, h0, matter, vacuum, curvature):
    """Integral of da/(a H) from z=99 in the model used by the zoom."""
    # An output aligned to a=1 can differ by roundoff from the requested
    # expansion factor. Keep the measured clock and the native aout tolerance.
    assert .01 <= a <= 1+1.e-11 and h0>0 and matter>0 and vacuum>0
    assert abs(matter+vacuum+curvature-1)<1e-6
    integral=quad(lambda x: math.sqrt(x/(matter+curvature*x+vacuum*x**3)),
                  .01,a,epsabs=1e-14,epsrel=1e-12)[0]
    if abs(curvature)<1e-7:
        ratio=math.sqrt(vacuum/matter)
        flat=2/(3*math.sqrt(vacuum))*(math.asinh(ratio*a**1.5)-math.asinh(ratio*.001))
        np.testing.assert_allclose(integral,flat,atol=1e-15,rtol=2e-6)
    # A Mpc in km has the same numerical value as a kpc in metres.
    return integral*M_PER_KPC/h0/(1e6*365.25*86400)


def pair(models):
    rows={}
    for name,(info,summary) in models.items():
        h=read_info(info)
        s=json.loads(summary.read_text())
        np.testing.assert_allclose([s["aexp"],s["step"]],[h["aexp"],h["nstep_coarse"]],rtol=1e-12)
        assert s["model"]==name
        dt=elapsed_myr(h["aexp"],h["H0"],h["omega_m"],h["omega_l"],h["omega_k"])
        rows[name]=dict(aexp=s["aexp"],step=s["step"],elapsed_myr=dt,stars=s["active_stars"],
                        sinks=s["sinks"],peak_tagged_hydrogen_cm3=s["peak_tagged_hydrogen_cm3"])
    np.testing.assert_allclose(rows["q"]["aexp"],rows["l"]["aexp"],rtol=1e-11,atol=0)
    return dict(models=rows,proper_time_ratio=rows["q"]["elapsed_myr"]/rows["l"]["elapsed_myr"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for m in ("q","l"):
        parser.add_argument("--"+m,nargs=2,type=Path,required=True,metavar=("INFO","SUMMARY"))
    args=parser.parse_args()
    print(json.dumps(pair(vars(args)),indent=2,allow_nan=False))
