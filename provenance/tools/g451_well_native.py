"""Verify both sides of the G451 gravity refresh on native level-12 leaves."""
from contextlib import ExitStack
import os

import numpy as np


CHUNK = 32768
HEADER_BYTES = 8 * 8
ROW_BYTES = 10 * 8


def _header(stream, step, phase, rank, count):
    size = os.fstat(stream.fileno()).st_size
    rows, remainder = divmod(size - HEADER_BYTES, ROW_BYTES)
    if remainder or not 0 <= rows <= count:
        raise ValueError(f"Invalid native file size in {stream.name}")
    h = np.fromfile(stream, dtype="<f8", count=8)
    if (h.size != 8 or not np.isfinite(h).all()
            or not np.array_equal(h[:4], [step, phase, 12, rank])
            or h[7] != count or h[4] <= 0 or h[6] <= 0):
        raise ValueError(f"Invalid native header in {stream.name}")
    return rows, tuple(map(float, h[4:7]))


def _read(stream, n):
    data = np.fromfile(stream, dtype="<f8", count=10*n)
    if data.size != 10*n or not np.isfinite(data).all():
        raise ValueError(f"Truncated or nonfinite native records in {stream.name}")
    return data.reshape(n, 10)


def _indices(ids, size):
    if np.any((ids < 0) | (ids >= size) | (ids != np.floor(ids))):
        raise ValueError("Invalid native cell index")
    return ids.astype(np.intp)


def _energies(rows):
    kinetic = .5 * np.sum(rows[:, 6:9]**2, axis=1) / rows[:, 5]
    internal = rows[:, 9] - kinetic
    if np.any(internal <= 0):
        raise ValueError("Nonpositive thermal energy in native leaves")
    return internal, kinetic


def _check(ref, old, new, audit):
    # Rows contain id, phi, force, density, momentum and total energy.
    # The checkpoint array stores thermal and kinetic energy separately.
    if (not np.isfinite(ref).all() or np.any(ref[:, 10] != 1)
            or np.any(ref[:, 0] <= 0) or np.any(ref[:, 4] <= 0)
            or np.any(ref[:, 5] < 0)
            or not np.array_equal(ref[:, 6:10], old[:, 1:5])
            or not np.array_equal(ref[:, 0], old[:, 5])
            or not np.array_equal(old[:, 5], new[:, 5])):
        raise ValueError("Inconsistent coverage, density or saved gravity")
    expected = np.column_stack((ref[:, 1:4], ref[:, 4] + ref[:, 5]))
    observed = old[:, 6:10]
    if not np.array_equal(np.sign(expected), np.sign(observed)):
        raise ValueError("Momentum or total energy changed sign before synchronization")
    ulp = np.abs(np.abs(expected).view(np.int64) - np.abs(observed).view(np.int64))
    p, e = int(ulp[:, :3].max()), int(ulp[:, 3].max())
    if p > 2 or e > 3:
        raise ValueError(f"Native checkpoint mismatch in ULPs (momentum {p}, energy {e})")
    audit["max_momentum_ulp"] = max(audit["max_momentum_ulp"], p)
    audit["max_energy_ulp"] = max(audit["max_energy_ulp"], e)

    f0, f1 = old[:, 2:5], new[:, 2:5]
    p0, p1 = old[:, 6:9], new[:, 6:9]
    half = .5 * audit["dt"] * old[:, 5:6]
    scale = np.maximum(np.abs(p0), np.abs(p1)) + half * np.maximum(np.abs(f0), np.abs(f1))
    residual = np.abs((p1 - p0) - half * (f1 - f0)) / np.maximum(scale, 1.e-50)
    thermal = np.abs(_energies(new)[0] - _energies(old)[0]) / np.maximum(old[:, 9], new[:, 9])
    if not (residual.max() < 5.e-14 and thermal.max() < 5.e-14):
        raise ValueError("Gravity half kick or internal energy check failed")
    for key, values in (("momentum_error_over_local_scale", residual),
                        ("internal_energy_error_over_total", thermal)):
        audit[key] = max(audit[key], float(values.max()))
    for name, diff in (("phi", new[:, 1:2] - old[:, 1:2]), ("force", f1 - f0)):
        audit["changed_" + name] += int(np.count_nonzero(np.any(diff != 0, axis=1)))
        key = "max_abs_delta_" + name
        audit[key] = max(audit[key], float(np.abs(diff).max()))


def refresh(root, field, mask, *, step, aexp, time, ranks=8):
    """Check the full selection before replacing its saved gas and gravity in place.

    Use the C-order indices of the mask. Each selected cell must be one
    native leaf. The caller checks the level inventory before requesting it.
    The force change in the audit is the largest absolute component change.
    """
    if (mask.ndim != 3 or mask.dtype != np.bool_ or mask.size > 2**53
            or field.shape != (*mask.shape, 11) or field.dtype != np.float64
            or not field.flags.c_contiguous or not field.flags.writeable
            or np.may_share_memory(field, mask)):
        raise ValueError("Expected an independent 3D mask and writable C-order checkpoint")
    if (not isinstance(ranks, (int, np.integer)) or not 1 <= ranks <= 99999
            or not isinstance(step, (int, np.integer)) or not 0 <= step <= 2**53
            or not np.isfinite([aexp, time]).all() or aexp <= 0):
        raise ValueError("Invalid rank count or checkpoint clock")
    remaining = mask.flatten(order="C")
    count = int(np.count_nonzero(remaining))
    if count == 0:
        raise ValueError("Empty native selection")
    flat = field.reshape(-1, 11)
    audit = dict(step=int(step), cells=count, rank_cells=[], max_momentum_ulp=0,
                 max_energy_ulp=0, changed_phi=0, changed_force=0,
                 max_abs_delta_phi=0., max_abs_delta_force=0.,
                 momentum_error_over_local_scale=0., internal_energy_error_over_total=0.)
    clock = None
    with ExitStack() as files, np.errstate(over="raise", invalid="raise", divide="raise"):
        updated = []
        for rank in range(1, ranks + 1):
            streams = []
            for phase in (1, 2):
                stream = files.enter_context((root / f"well_{phase}_{rank:05d}.bin").open("rb"))
                rows, stamp = _header(stream, step, phase, rank, count)
                if clock is None:
                    clock = stamp
                    if not np.allclose(clock[:2], [aexp, time], rtol=2.e-14, atol=0):
                        raise ValueError("Native time differs from checkpoint")
                    audit.update(aexp=clock[0], time=clock[1], dt=clock[2])
                if stamp != clock or (phase == 2 and rows != audit["rank_cells"][-1]):
                    raise ValueError("Native phase or rank mismatch")
                if phase == 1:
                    audit["rank_cells"].append(rows)
                streams.append(stream)
            for start in range(0, rows, CHUNK):
                old, new = (_read(s, min(CHUNK, rows - start)) for s in streams)
                if not np.array_equal(old[:, 0], new[:, 0]):
                    raise ValueError("Native ownership or cell order changed")
                ids = _indices(old[:, 0], mask.size)
                if not remaining[ids].all() or np.unique(ids).size != ids.size:
                    raise ValueError("Duplicate or unrequested native cell")
                remaining[ids] = False
                _check(flat[ids], old, new, audit)
            updated.append(streams[1])
        if remaining.any():
            raise ValueError("Missing native leaves")

        # Rewind the same streams to avoid keeping a second field in memory.
        for stream, rows in zip(updated, audit["rank_cells"]):
            stream.seek(HEADER_BYTES)
            for start in range(0, rows, CHUNK):
                new = _read(stream, min(CHUNK, rows - start))
                ids = _indices(new[:, 0], mask.size)
                thermal, kinetic = _energies(new)
                flat[ids, :4] = new[:, 5:9]
                flat[ids, 4] = thermal
                flat[ids, 5] = kinetic
                flat[ids, 6:10] = new[:, 1:5]
    return audit
