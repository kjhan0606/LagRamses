"""Compare prescribed lagCAMB acceleration histories with unit-box KDK transport."""
import json
from pathlib import Path
import sys

import numpy as np

from current_units import CurrentUnits, C_KMS


def replay(samples,k,mesh,initial):
    """Propagate every basis column without resetting to the intermediate samples."""
    if len(samples)<2 or initial.a!=float(samples[0]["scale_factor"]):
        raise ValueError("Unmatched initial epoch")
    def endpoint(s):
        a = float(s["scale_factor"])
        ratio = a/initial.a
        units = CurrentUnits(a,initial.href_per_s,initial.length_cm*ratio,initial.time_s*ratio**2)
        mode = units.mode(s["ordinary_volume_chart"],k,mesh)
        return mode["drift"],units.mesh_acceleration(s,k,mesh)

    v,f = endpoint(samples[0])
    x = np.zeros_like(v)
    for left,right in zip(samples,samples[1:]):
        dt = initial.interval(left,right,k,mesh)["dt_code"]
        target,next_force = endpoint(right)
        if target.shape!=v.shape:
            raise ValueError("Changing basis")
        half = v+.5*dt*f
        x += dt*half
        v = half+.5*dt*next_force
        f = next_force
    ref = initial.interval(samples[0],samples[-1],k,mesh)
    errors = dict(offset=x-ref["offset"],drift=v-target,
                  count=-np.pi*2*initial.mode(samples[0]["ordinary_volume_chart"],k,mesh)["cycles"]
                        *(x-ref["offset"])+ref["count_error"])
    if not all(np.isfinite(row).all() for row in errors.values()):
        raise ValueError("Nonfinite replay")
    return {key:value.tolist() for key,value in errors.items()}


def compare(report):
    if (report["physical_transfer_functions"] is not False or report["primordial_initial_modes"] is not False
            or [case["branch"] for case in report["cases"]]!=[1,-1] or len(report["basis"])!=12):
        raise ValueError("Expected both diagnostic branches")
    k = float(report["k"])
    # One wavelength in the box. Href and the reference code clock cancel
    # from dimensionless transport when dtau/dt_code = a^2.
    box = 2*np.pi/k
    results = []
    for case in report["cases"]:
        s = case["samples"]
        if len(s)!=3 or len(s[0]["ordinary_volume_chart"]["ordinary_count"])!=12:
            raise ValueError("Expected three endpoints on the full basis")
        a = float(s[0]["scale_factor"])
        units = CurrentUnits(a,1.,a*C_KMS*1.e5*box,a*a)
        results.append(dict(branch=case["branch"],one_step=replay(s[::2],k,16,units),
                            two_steps=replay(s,k,16,units)))
    return dict(basis=report["basis"],cases=results,physical_transfer_functions=False,
                box_z=box,dtau_per_code_time="a^2",errors="replay minus reference")


if __name__=="__main__":
    print(json.dumps(compare(json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
