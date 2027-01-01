"""Diagnose low-order face rejection in the z=9 QUMOND parent. No flux edits."""
from decimal import Decimal as D, localcontext
import json
import math
from pathlib import Path
import re
import sys


def internal(u):
    return u[4] - sum(x*x for x in u[1:4])/(2*u[0])


def explain(u):
    # Input doubles are converted exactly. Report decimal strings to preserve
    # the sign and scale of values below the smallest normal binary64 number.
    rho = u[0]
    energy = internal(u) if rho > 0 else None
    return dict(density=str(rho), internal=str(energy) if energy is not None else None,
                below_or_at_floor=rho <= D(1.e-10),
                nonpositive_internal=energy is None or energy <= 0,
                negative_passives={str(j): str(q) for j, q in enumerate(u[5:], 6) if q < 0})


def physical(u, d):
    pressure = D(2)/3*internal(u)
    v = u[d]/u[0]
    if pressure <= 0 or u[0] <= D(1.e-10) or min(u[5:]) < 0:
        raise ValueError("Unexpected inadmissible face input")
    f = [v*x for x in u]
    f[d] += pressure
    f[4] += v*pressure
    return f, abs(v)+(D(5)/3*pressure/u[0]).sqrt()


def numbers(line, key, size):
    name, *values = line.split()
    if name != "PEAK_FACE_"+key or len(values) != size:
        raise ValueError("Missing or disordered face evidence")
    values = [D(float(x)) for x in values]
    if not all(x.is_finite() for x in values):
        raise ValueError("Nonfinite face data")
    return values


def analyse(lines):
    with localcontext() as ctx:
        ctx.prec = 90
        axis, dt_dx, cfl = numbers(lines[0], "LOW_ORDER", 3)
        if axis not in (1, 2, 3) or not 0 < cfl < 1 or dt_dx <= 0:
            raise ValueError("Unexpected direction or six-face CFL")
        keys = ("LEFT", "RIGHT", "LOW_FLUX", "LOW_LEFT", "LOW_RIGHT")
        l, r, logged, left, right = [numbers(line, key, 18) for key, line in zip(keys, lines[1:6], strict=True)]
        fl, al = physical(l, int(axis))
        fr, ar = physical(r, int(axis))
        a = max(al, ar)
        if abs(6*dt_dx*a-cfl) > D("1e-11")*cfl:
            raise ValueError("Inconsistent wave speed")
        low = [dt_dx*(x+y-a*(v-u))/2 for x, y, u, v in zip(fl, fr, l, r)]
        result = dict(axis=int(axis), dt_dx=float(dt_dx), cfl=float(cfl), sides={})
        for side, start, f, sign, output in (("left", l, fl, 1, left), ("right", r, fr, -1, right)):
            def replay(flux):
                return [u+6*sign*(dt_dx*x-z) for u, x, z in zip(start, f, flux)]
            recalculated = replay(low)
            # Bound errors against the magnitudes of all update terms, not
            # against the residual of nearly cancelling quantities.
            for i in range(18):
                size = abs(start[i])+6*dt_dx*(abs(fl[i])+abs(fr[i])+a*(abs(l[i])+abs(r[i])))
                tol = D("1e-10")*size+D("1e-305")
                if abs(recalculated[i]-output[i]) > tol or abs(low[i]-logged[i]) > tol:
                    raise ValueError("Inconsistent face vectors")
            kinetic = sum(float(x)**2 for x in output[1:4]) if output[0] > 0 else None
            result["sides"][side] = dict(stored=explain(output), recomputed=explain(recalculated),
                stored_flux_replay=explain(replay(logged)),
                python_binary64_internal=(float(output[4])-.5*kinetic/float(output[0])
                                          if kinetic is not None else None))
        return result


def gate(run, reference):
    text = (run/"rank_0.log").read_text()
    for key in ("Run completed", "IC/namelist omega_b consistent:", "Reading file ic8/ic_pvar_00013",
                "FFTW3 CPU direct Poisson solver enabled", "RAR_QUMOND_FFT_PRECOND_V1"):
        if key not in text:
            raise ValueError("Missing pilot marker "+key)
    def inventory(log):
        chunks = re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(\w+)\s+", log)
        rows = [list(map(float, c.split()[:33])) for c in chunks[2::2]]
        if len(rows) != 8 or any(len(row) != 33 or not all(map(math.isfinite, row)) for row in rows):
            raise ValueError("Incomplete inventory")
        return chunks[1::2], rows
    phases, actual = inventory(text)
    expected, archived = inventory((reference/"rank_0.log").read_text())
    if phases != expected:
        raise ValueError("Changed pilot phases")
    label = json.loads((reference/"origin.json").read_text())["predicted_mass"]
    for i, (row, old) in enumerate(zip(actual, archived)):
        if (row[0] != i//4 or row[2] != 18 or not math.isclose(row[20], label, rel_tol=3.e-6)
                or not all(math.isclose(x, y, rel_tol=1.e-10, abs_tol=1.e-14 if 4 <= j <= 6 else 1.e-20) for j, (x, y) in enumerate(zip(row, old)))):
            raise ValueError("Pilot inventory differs from the verified tracer run")
    for rank in range(16):
        log = (run/f"rank_{rank}.log").read_text()
        rows = [line.split() for line in log.splitlines() if line.startswith("PEAK_EINT_STAGE ")]
        if len(rows) != 14 or any(len(row) != 10 or not all(math.isfinite(float(x)) for x in row[8:]) for row in rows):
            raise ValueError("Incomplete thermal accounting")
        for i, row in enumerate(rows):
            if (list(map(int, row[1:6])) != [rank+1, i//7, 8, i%7, 1048576]
                    or (i%7 != 1 and (int(row[6]) or not float(row[8]) > 0))):
                raise ValueError("Invalid thermal state in the pilot")
    return dict(two_steps=True, inventories=len(actual), tracer_mass=actual[-1][20])


def outcome(folder, status):
    found = []
    for rank in range(16):
        text = (folder/f"rank_{rank}.log").read_text()
        lines = text.splitlines()
        if re.search(r"failed to converge|did not converge|NaN/Inf detected|godunov[+]sync lev=", text, re.I):
            raise ValueError("Unrelated solver failure")
        for i, line in enumerate(lines):
            if not line.startswith("PEAK_FACE_LOW_ORDER "):
                continue
            marks = [s.split() for s in lines[:i] if s.startswith("PEAK_EINT_STAGE ")]
            if not marks or len(lines) <= i+6 or lines[i+6].strip() != "low order direction failed":
                raise ValueError("Incomplete face record")
            last = marks[-1]
            if int(last[1]) != rank+1 or last[3:7] != ["8", "0", "1048576", "0"]:
                raise ValueError("Missing pre-face record")
            step = int(last[2])
            data = analyse(lines[i:i+6])
            found.append(dict(rank=rank, step=step, matches_old_rank_and_step=(rank, step) == (11, 1431),
                              first_order=data, raw=lines[i:i+6]))
    if status:
        if not found or not any(f["matches_old_rank_and_step"] for f in found):
            raise ValueError("Failed without a matching face record")
        return dict(status="reproduced_rejection", launcher_exit=status, faces=found)
    log = (folder/"rank_0.log").read_text()
    if found or "Run completed" not in log or not re.search(r"Main step=\s*1432\b", log):
        raise ValueError("Replay did not reach the requested endpoint")
    return dict(status="not_reproduced_through_step_1432", launcher_exit=status)


if __name__ == "__main__":
    if sys.argv[1] == "gate":
        result = gate(Path("pilot"), Path(sys.argv[2]))
    else:
        result = outcome(Path("replay"), int(sys.argv[1]))
    print(json.dumps(result, indent=2, allow_nan=False))
