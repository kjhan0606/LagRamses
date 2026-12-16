"""Audit signed wave flux, returned parent credit and committed mass."""

from collections import Counter
import math


def audit_flux(lines, steps, level, *, half_drifts_per_step=2):
    records = []
    for line in lines:
        if "RAR_FDM_FLUX_V1" not in line:
            continue
        row = line.split("RAR_FDM_FLUX_V1", 1)[1].split()
        if len(row) != 29:
            raise ValueError("Incomplete three-dimensional FDM flux record")
        step, actual_level = map(int, row[:2])
        dt, relative_residual, mass_bound, fine, requested, applied, unapplied, missing, dropped = map(float, row[2:11])
        signed, unsigned, counts = (list(map(float, row[i:i+6])) for i in (11, 17, 23))
        if (actual_level != level or dt <= 0 or relative_residual < 0 or mass_bound < 0
                or min(counts) <= 0 or any(not float.is_integer(c) for c in counts)
                or missing or dropped or min(unsigned) < 0 or unapplied < 0
                or not all(math.isfinite(float(value)) for value in row[2:])):
            raise ValueError("Unusable FDM boundary coverage or flux")
        scale = math.fsum(unsigned)
        if scale <= 0:
            raise ValueError("No measurable interface transport")
        model = math.fsum(signed)
        records.append(dict(step=step, level=level, half_drift=dt, cn_relative_residual=relative_residual,
                            cn_mass_error_bound=mass_bound, face_counts=counts, signed_face_mass=signed,
                            unsigned_face_mass=unsigned, fine_mass_change=fine, parent_requested=requested,
                            parent_applied=applied, unapplied_mass_l1=unapplied,
                            fine_minus_modeled_flux_over_unsigned=(fine-model)/scale,
                            modeled_plus_requested_over_unsigned=(model+requested)/scale,
                            requested_minus_applied_over_unsigned=(requested-applied)/scale,
                            closure_over_unsigned=(fine+applied)/scale))
    if Counter(record["step"] for record in records) != {step: half_drifts_per_step for step in range(steps)}:
        raise ValueError("Wrong number of measured CN half-drifts per coarse step")
    return records


def audit_subcycles(lines, clock_records, steps, parent, flux):
    """Check the deferred credit against both fine steps and the gas clock."""
    child = parent + 1
    dispatched = [line.split("RAR_FDM_CHILD_DT_V1", 1)[1].split()
                  for line in lines if "RAR_FDM_CHILD_DT_V1" in line]
    finalized = [line.split("RAR_FDM_PARENT_DT_V1", 1)[1].split()
                 for line in lines if "RAR_FDM_PARENT_DT_V1" in line]
    if ([tuple(map(int, row[:3])) for row in dispatched] !=
            [(step, child, cycle) for step in range(steps) for cycle in (1, 2)]
            or [tuple(map(int, row[:2])) for row in finalized] != [(step, parent) for step in range(steps)]):
        raise ValueError("Wrong parent or child dispatch sequence")
    gas = {tuple(map(int, row[:3])): float(row[9]) for row in clock_records}
    result = []
    for step, row in enumerate(finalized):
        parent_dt, elapsed, requested, applied, rounding = map(float, row[2:])
        children = [float(record[3]) for record in dispatched[2*step:2*step+2]]
        if (parent_dt != gas[step, parent, 1] or parent_dt != elapsed
                or not math.isclose(parent_dt, math.fsum(children), rel_tol=1e-13)
                or any(dt != gas[step, child, cycle] for cycle, dt in enumerate(children, 1))):
            raise ValueError("Deferred FDM advance and gas intervals differ")
        drifts = [record for record in flux if record["step"] == step]
        if any(not math.isclose(drift["half_drift"], children[i//2]/2, rel_tol=1e-13)
               for i, drift in enumerate(drifts)):
            raise ValueError("A CN half-drift did not use the accepted child interval")
        scale = math.fsum(sum(record["unsigned_face_mass"]) for record in drifts)
        fine = math.fsum(record["fine_mass_change"] for record in drifts)
        registered = math.fsum(record["parent_applied"] for record in drifts)
        closure = (fine + applied)/scale
        if abs(registered-requested) > 1.e-10*scale or abs(closure) > 1.e-6:
            raise ValueError("Deferred parent credits do not close the fine wave exchange")
        result.append(dict(step=step, parent_dt=parent_dt, child_dt=children, fine_mass_change=fine,
                           registered_credit=registered, requested=requested, applied=applied,
                           parent_rounding_l1=rounding, closure_over_unsigned=closure))
    return result
