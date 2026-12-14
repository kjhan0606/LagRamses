"""Advance the coupled linear state in unit-box coordinates without imposing endpoint forces."""
import json
from pathlib import Path
import sys

import numpy as np

from current_units import CurrentUnits, C_KMS

FIELDS = ["zeta", "phihat", "zetahat", "ellhat", "chi", "D_twin"]
BASIS = FIELDS + [x+"_dot" for x in FIELDS]
PARTICLE = ["ordinary_count", "twin_count", "ordinary_dz_dtau", "twin_dz_dtau"]
ORDER = PARTICLE + ["ordinary_force", "twin_force"]


def array(values, shape):
    x = np.asarray(values, float)
    if x.shape != shape or not np.isfinite(x).all():
        raise ValueError("Invalid chart array")
    return x


def scales(a, k):
    # One wavelength per comoving box. Only the four particle rows change units.
    unit = CurrentUnits(a, 1., a*C_KMS*1.e5*(2*np.pi/k), a*a)
    d = np.ones(12)
    d[:2] = -1/(2*np.pi)
    d[2:4] = unit.dtau/unit.box_z
    return unit, d


def branch(case, k, advance=None):
    result = case["chart_transport"]
    if result["status"] in ("unresolved_fundamental","unresolved_chart","dependent_currents"):
        return dict(branch=case["branch"], status=result["status"], epoch=result["epoch"])
    names = result["coordinates"]
    if (result["status"] != "compared" or result["physical_transfer_functions"] is not False
            or result["primordial_initial_modes"] is not False or result["error_order"] != ORDER
            or len(names)!=12 or names[:4]!=PARTICLE or names[4:]!=[x for x in BASIS if x in names[4:]]):
        raise ValueError("Unexpected state coordinates or diagnostic scope")
    samples = case["samples"]
    if ([float(s["tau"]) for s in samples] != [0.,.0005,.001]
            or [s["epoch"] for s in result["steps"]] != [1,2]):
        raise ValueError("Unexpected chart epochs")
    unit, previous = scales(float(samples[0]["scale_factor"]), k)
    first = unit.mode(samples[0]["ordinary_volume_chart"], k, 16)
    # Initial lagCAMB fundamental matrix is the identity in BASIS order.
    state = array(np.vstack((first["displacement"], first["drift"],
                             np.eye(12)[[BASIS.index(x) for x in names[4:]]])), (12,12))
    compiled = state.copy()
    steps = []
    for step, s in zip(result["steps"], samples[1:], strict=True):
        unit, d = scales(float(s["scale_factor"]), k)
        transition = d[:,None]*array(step["transition"],(12,12))/previous
        force_matrix = unit.dtau**2/unit.box_z*array(step["force_from_state"],(2,12))/d
        state = array(transition @ state,(12,12))
        force = array(force_matrix @ state,(2,12))
        # Endpoint data enter only the comparison, never the update.
        target = unit.mode(s["ordinary_volume_chart"], k, 16)
        acceleration = unit.mesh_acceleration(s, k, 16)
        observed = array(np.vstack((target["displacement"],target["drift"],acceleration)),(6,12))
        difference = np.vstack((state[:4],force))-observed
        factor = np.r_[d[:4],np.full(2,unit.dtau**2/unit.box_z)]
        residual = np.linalg.norm(difference/factor[:,None],axis=1)
        error = residual/np.maximum(1.,np.linalg.norm(observed/factor[:,None],axis=1))
        reference = array(step["scaled_row_errors"],(6,))
        if np.any(reference < 0) or not np.isfinite(error).all():
            raise ValueError("Invalid endpoint errors")
        steps.append(dict(epoch=step["epoch"], count_error=(-2*np.pi*difference[:2]).tolist(),
                          drift_error=difference[2:4].tolist(), acceleration_error=difference[4:].tolist(),
                          scaled_row_errors=error.tolist(), high_precision_errors=reference.tolist(),
                          max_abs_error_difference=float(np.max(abs(error-reference)))))
        if advance is not None:
            compiled, acc = advance(float(samples[step["epoch"]-1]["scale_factor"]),unit.a,k,
                                    step["transition"],step["force_from_state"],compiled)
            rows = np.vstack((compiled,acc))
            expected = np.vstack((state,force))
            divisor = np.r_[d,np.full(2,unit.dtau**2/unit.box_z)]
            delta = (rows-expected)/divisor[:,None]
            relative = np.linalg.norm(delta,axis=1)/np.maximum(1.,np.linalg.norm(expected/divisor[:,None],axis=1))
            compiled_gap = (np.vstack((compiled[:4],acc))-observed)/factor[:,None]
            compiled_error = np.linalg.norm(compiled_gap,axis=1)/np.maximum(
                1.,np.linalg.norm(observed/factor[:,None],axis=1))
            if not np.isfinite(relative).all() or not np.isfinite(compiled_error).all():
                raise ValueError("Nonfinite compiled comparison")
            steps[-1]["fortran_endpoint_scaled_errors"] = compiled_error.tolist()
            steps[-1]["fortran_vs_numpy_scaled_rows"] = relative.tolist()
            steps[-1]["fortran_max_scaled_difference"] = float(relative.max())
        previous = d
    return dict(branch=case["branch"], status="compared", coordinates=names, steps=steps)


def compare(report, advance=None):
    if (report["basis"]!=BASIS or report["k"]!=10 or report["physical_transfer_functions"] is not False
            or report["primordial_initial_modes"] is not False or [c["branch"] for c in report["cases"]]!=[1,-1]):
        raise ValueError("Require the two coupled diagnostic branches at k=10")
    return dict(cases=[branch(c,report["k"],advance) for c in report["cases"]], basis=BASIS, error_order=ORDER,
                physical_transfer_functions=False, primordial_initial_modes=False,
                errors="propagated minus reference, ordinary then twin", dtau_per_code_time="a^2")


if __name__ == "__main__":
    print(json.dumps(compare(json.loads(Path(sys.argv[1]).read_text())),allow_nan=False,indent=2))
