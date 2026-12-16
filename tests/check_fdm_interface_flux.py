"""Audit signed wave flux, returned parent credit and committed mass."""

from collections import Counter
import math


def audit_flux(lines, steps, level):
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
    if Counter(record["step"] for record in records) != {step: 2 for step in range(steps)}:
        raise ValueError("Expected two measured CN half-drifts per completed coarse step")
    return records
